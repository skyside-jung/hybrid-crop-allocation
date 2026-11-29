import csv,zipfile
from pathlib import Path
import numpy as np
from legacy_income import cells
from confirmation import fast
from reproduce import VBRng
R=Path(__file__).parent; D=R.parent
z=np.load(R/'private_inputs.npz'); A,S,W,T,E=[z[k] for k in ['area','suitability','connectivity','target','economic']]
names='참깨 노지감귤 콩 옥수수 사과 생강 유채 수박 배 대파 들깨 가을감자 고구마 토마토 배추 맥주보리 시설가지 고추'.split()
if (D/'20개 작물 소득집 자료.zip').exists():
 with zipfile.ZipFile(D/'20개 작물 소득집 자료.zip') as f,open(R/'historical_economics_audit.csv','w',encoding='utf-8-sig',newline='') as o:
  w=csv.writer(o);w.writerow(['crop_code','filename_crop','actual_crop','source_year','gross_revenue','operating_cost','income','income_over_operating','legacy_coefficient','difference'])
  for i,name in enumerate(names):
   c=cells(f.read(next(n for n in f.namelist() if n.endswith('/'+name+'.xls')))); rev,cost,inc=[c[r,7] for r in (4,8,10)];ratio=inc/cost;w.writerow([i+1,name,c[0,1],c[1,1],rev,cost,inc,ratio,E[i],ratio-E[i]]);print(name,round(ratio,4),E[i])
with open(D/'crop_economics_2025.csv',encoding='utf-8-sig') as f: db=list(csv.DictReader(f))
def lookup(crop,region='전국'):
 a=[r for r in db if r['crop']==crop and r['region']==region];assert len(a)==1,(crop,region);return a[0]
active=np.flatnonzero(T>0);base=[lookup(c) for c in ['사과','들깨','고추']];print('regions',sorted({r['region'] for r in db if r['crop']=='사과'}),flush=True)
region=next(r['region'] for r in db if r['crop']=='사과' and r['region'] in ['충북','충청북도']);reg=[lookup(c,region) for c in ['사과','들깨']]+[base[2]]
def ratios(rs,key):return [float(r[key]) for r in rs]
scenarios=[('historical',E[active]),('2025_gross_operating',ratios(base,'gross_over_operating')),('2025_income_operating',ratios(base,'income_over_operating')),('2025_gross_production',ratios(base,'gross_over_production')),('2025_regional_mixed',ratios(reg,'income_over_operating')),('2025_paprika',ratios(base[:2]+[lookup('시설파프리카(착색단고추)')],'income_over_operating'))]
ii,kk=np.where(np.triu(W>.04,1));ww=W[ii,kk];ids=np.arange(len(A));N=len(A); common=E.copy();common[active]=scenarios[2][1]
cols=['scenario','seed','error_ha','suitability','same_edge','weighted_edge','adjusted_edge','stable_last50','tolerance_met','common_economic_index'];rows=[];alloc=[]
for name,values in scenarios:
 e=E.copy();e[active]=values
 for seed in range(101,201):
  h=fast(A,S,W,T,e,VBRng(seed).state,False,.04,1,15.); c=h[-50:]-1
  area=np.stack([(c==j)@A for j in active],axis=1);err=np.abs(area-T[active]).sum(1)/100; a=S[ids,c];suit=(a*A).sum(1)/A.sum();eq=c[:,ii]==c[:,kk];p=eq.mean(1);pw=(eq*ww).sum(1)/ww.sum();n=np.stack([(c==j).sum(1) for j in active],axis=1);pe=(n*(n-1)).sum(1)/(N*(N-1));adj=(p-pe)/(1-pe)
  rows.append([name,seed,err.mean(),suit.mean(),p.mean(),pw.mean(),adj.mean(),int(np.all(h[-50:]==h[-1])),int(err[-1]<=.15+1e-9),(a*A*common[c]).sum(1).mean()]);alloc.append([name,seed,*h[-1]])
 print(name,values,flush=True)
for file,header,data in [('economics_runs.csv',cols,rows),('economics_allocations.csv',['scenario','seed',*[f'parcel_{i+1}' for i in range(N)]],alloc),('economics_scenarios.csv',['scenario','apple','perilla','pepper'],[[n,*v] for n,v in scenarios]),('economics_summary.csv',['scenario',*cols[2:]],[[name,*np.array([r[2:] for r in rows if r[0]==name]).mean(0)] for name,v in scenarios])]:
 with open(R/file,'w',newline='') as f:w=csv.writer(f);w.writerow(header);w.writerows(data)
