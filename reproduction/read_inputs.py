import zipfile, re
from pathlib import Path
from lxml import etree as ET
import numpy as np
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
def sheets(path):
    z=zipfile.ZipFile(path); ss=[]
    if 'xl/sharedStrings.xml' in z.namelist():
        ss=[''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml')).findall('s:si',NS)]
    root=ET.fromstring(z.read('xl/workbook.xml')); out={}
    rel=ET.fromstring(z.read('xl/_rels/workbook.xml.rels')); targets={e.get('Id'):e.get('Target').lstrip('/') for e in rel}
    for s in root.findall('s:sheets/s:sheet',NS):
        p=targets[s.get('{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id')]; p=p if p.startswith('xl/') else 'xl/'+p
        cells={}; forms={}
        for c in ET.fromstring(z.read(p)).findall('.//s:c',NS):
            v=c.find('s:v',NS); f=c.find('s:f',NS); a=c.get('r'); t=c.get('t')
            if f is not None: forms[a]=f.text
            if v is not None and v.text is not None:
                val=v.text
                if t=='s': val=ss[int(val)]
                elif t not in ('str','e'):
                    try: val=float(val); val=int(val) if val.is_integer() else val
                    except ValueError: pass
                cells[a]=val
            elif t=='inlineStr': cells[a]=''.join(c.find('s:is',NS).itertext())
        out[s.get('name')]=(cells,forms)
    return out

def col(n):
    s=''
    while n: n,r=divmod(n-1,26); s=chr(65+r)+s
    return s

def matrix(c,r0,c0,n,m):
    return np.array([[c.get(f'{col(j)}{i}',np.nan) for j in range(c0,c0+m)] for i in range(r0,r0+n)])

if __name__=='__main__':
    for p in [*Path(__file__).resolve().parent.parent.glob('reverse*'),Path(__file__).resolve().parent.parent/'distancematrix.xlsx',Path(__file__).resolve().parent.parent/'재배적지자료작물별분류.xlsx']:
        print('\n',p)
        for name,(c,f) in sheets(p).items():
            print(name,len(c),len(f)); print(list(c.items())[:30]); print('FORM',list(f.items())[:8]);
            if name=='variable':
                for i in range(1,32):print(i,[c.get(f'{col(j)}{i}') for j in range(1,10)])
            if name=='result':
                for i in [1,2,3,29,30,31,32,33,430]:print(i,[c.get(f'{col(j)}{i}') for j in range(1,25)])
