"""Minimal compound-file and MS-OVBA stream reader; no Excel execution."""
import struct,zipfile,sys
from pathlib import Path

def streams(b):
    u=lambda o:struct.unpack_from('<I',b,o)[0]
    ss=1<<struct.unpack_from('<H',b,30)[0]; ms=1<<struct.unpack_from('<H',b,32)[0]
    def sec(i):return b[(i+1)*ss:(i+2)*ss]
    fatids=list(struct.unpack_from('<109I',b,76)); nxt=u(68)
    for _ in range(u(72)):
        a=struct.unpack('<'+'I'*(ss//4),sec(nxt));fatids.extend(a[:-1]);nxt=a[-1]
    fat=[]
    for i in fatids[:u(44)]:fat.extend(struct.unpack('<'+'I'*(ss//4),sec(i)))
    def chain(i,table,read):
        out=[];seen=set()
        while i<0xfffffffa and i<len(table) and i not in seen:
            seen.add(i);out.append(read(i));i=table[i]
        return b''.join(out)
    d=chain(u(48),fat,sec); entries=[]
    for o in range(0,len(d),128):
        e=d[o:o+128];n=struct.unpack_from('<H',e,64)[0]
        if n>=2:entries.append((e[:n-2].decode('utf-16le'),e[66],struct.unpack_from('<I',e,116)[0],struct.unpack_from('<Q',e,120)[0]))
    root=next(e for e in entries if e[1]==5); mini=chain(root[2],fat,sec)[:root[3]]
    mf=chain(u(60),fat,sec); mft=struct.unpack('<'+'I'*(len(mf)//4),mf)
    for name,typ,start,size in entries:
        if typ==2:yield name,(chain(start,mft,lambda i:mini[i*ms:(i+1)*ms]) if size<u(56) else chain(start,fat,sec))[:size]

def decompress(b):
    if b[0]!=1:raise ValueError()
    p=1;out=bytearray()
    while p<len(b):
        h=struct.unpack_from('<H',b,p)[0];end=p+(h&4095)+3;p+=2
        if (h>>12)&7!=3 or end>len(b):raise ValueError()
        if not h&32768:out.extend(b[p:end]);p=end;continue
        chunk=bytearray()
        while p<end:
            flags=b[p];p+=1
            for bit in range(8):
                if p>=end:break
                if flags&(1<<bit):
                    v=struct.unpack_from('<H',b,p)[0];p+=2;bits=max(4,(len(chunk)-1).bit_length());mask=0xffff>>bits;length=(v&mask)+3;offset=(v>>(16-bits))+1
                    if offset>len(chunk):raise ValueError()
                    for _ in range(length):chunk.append(chunk[-offset])
                else:chunk.append(b[p]);p+=1
                if len(chunk)>4096:raise ValueError()
        out.extend(chunk)
    return bytes(out)
if __name__=='__main__':
    p=Path(sys.argv[1]);out=Path(__file__).parent/'vba';out.mkdir(exist_ok=True)
    for name,data in streams(zipfile.ZipFile(p).read('xl/vbaProject.bin')):
        for i,v in enumerate(data):
            if v!=1:continue
            try:s=decompress(data[i:])
            except Exception:continue
            if s.startswith(b'Attribute VB_Name'):
                print(name,i,len(s));(out/(name+'.bas')).write_text(s.decode('cp949',errors='replace'));break
