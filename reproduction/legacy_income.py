import zipfile,struct,re
from pathlib import Path
from extract_vba import streams

def cells(b):
 w=dict(streams(b))['Workbook']; p=0; ss=[]; c={}; active=False
 while p+4<=len(w):
  r,l=struct.unpack_from('<HH',w,p);d=w[p+4:p+4+l];p+=4+l
  if r==0xfc:
   active=True; pos=8
   while pos<len(d):
    n,f=struct.unpack_from('<HB',d,pos);pos+=3;size=n*(2 if f&1 else 1);ss.append(d[pos:pos+size].decode('utf-16le' if f&1 else 'latin1'));pos+=size
   continue
  if active and r==0x3c:
   n,f=struct.unpack_from('<HB',d); assert len(d)==3+n*(2 if f&1 else 1);ss.append(d[3:].decode('utf-16le' if f&1 else 'latin1'));continue
  active=False
  if r==0xfd:
   a,k,_,i=struct.unpack_from('<HHHI',d);c[a,k]=ss[i]
  if r==0x203:
   a,k,_=struct.unpack_from('<HHH',d);c[a,k]=struct.unpack_from('<d',d,6)[0]
  if r==0x27e:
   a,k,_,v=struct.unpack_from('<HHHI',d); x=struct.unpack('<i',struct.pack('<I',v))[0]>>2 if v&2 else struct.unpack('<d',struct.pack('<II',0,v&~3))[0];c[a,k]=x/100 if v&1 else x
 return c
if __name__=='__main__':
 z=zipfile.ZipFile(Path(__file__).resolve().parent.parent/'20개 작물 소득집 자료.zip')
 for n in z.namelist():
  if not n.endswith('.xls'):continue
  print('\n',n)
  c=cells(z.read(n))
  for r in sorted({r for r,k in c}): print(r,[(k,v) for (i,k),v in sorted(c.items()) if i==r])
