import numpy as np,pandas as pd,time
from pathlib import Path
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
import sys
R=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
O=Path(__file__).parent
z=np.load(R/'private_inputs.npz'); A,S,W,T,E=[z[k] for k in ['area','suitability','connectivity','target','economic']]; active=np.flatnonzero(T>0); S=S[:,active]; T=T[active]; E=E[active]; N,J=S.shape; ii,kk=np.where(np.triu(W>.04,1)); M=len(ii); ww=W[ii,kk]; n=N*J; m=n+J+M
base=pd.read_csv(R.parent/'parcel_map_crosswalk.csv'); 
# constraints: one crop; total absolute area deviation <=15 a; d_e >= x_ij-x_kj and reverse.
rr=[];cc=[];vv=[];lo=[];hi=[]
def add(idx,val,l=-np.inf,h=np.inf):
 r=len(lo);rr.extend([r]*len(idx));cc.extend(idx);vv.extend(val);lo.append(l);hi.append(h)
for i in range(N):add(list(range(i*J,(i+1)*J)),[1]*J,1,1)
for j in range(J):
 idx=list(range(j,n,J))+[n+j];add(idx,list(A)+[-1],h=T[j]);add(idx,list(-A)+[-1],h=-T[j])
add(list(range(n,n+J)),[1]*J,h=15)
for e,(i,k) in enumerate(zip(ii,kk)):
 for j in range(J):
  add([i*J+j,k*J+j,n+J+e],[1,-1,-1],h=0);add([i*J+j,k*J+j,n+J+e],[-1,1,-1],h=0)
B=coo_matrix((vv,(rr,cc)),shape=(len(lo),m)).tocsc();bounds=Bounds(np.zeros(m),np.r_[np.ones(n),np.full(J,np.inf),np.ones(M)]); integ=np.r_[np.ones(n),np.zeros(J+M)]
def metrics(c):
 area=np.bincount(c,weights=A,minlength=J); count=np.bincount(c,minlength=J); pe=(count*(count-1)).sum()/(N*(N-1)); eq=c[ii]==c[kk]; p=eq.mean(); pw=eq@ww/ww.sum(); return dict(error_ha=np.abs(area-T).sum()/100,suitability=(A*S[np.arange(N),c]).sum()/A.sum(),economic_index=(A*S[np.arange(N),c]*E[c]).sum(),same_edge=p,adjusted_edge=(p-pe)/(1-pe),weighted_edge=pw,adjusted_weighted=(pw-pe)/(1-pe))
# obtain same-seed ABM from map crosswalk by explicit column

G=np.triu((W>.04).astype(int),1);G=G+G.T

def refine(c,floor):
 c=c.copy()
 for step in range(200):
  q=np.bincount(c,weights=A,minlength=J);s=(A*S[np.arange(N),c]).sum();neighbors=G@np.eye(J)[c];best=0;move=None
  for i in range(N):
   a=c[i]
   for b in range(J):
    if a==b:continue
    d=neighbors[i,b]-neighbors[i,a]
    if d<=best:continue
    q2=q.copy();q2[a]-=A[i];q2[b]+=A[i];s2=s+A[i]*(S[i,b]-S[i,a])
    if np.abs(q2-T).sum()<=15+1e-8 and (floor is None or s2>=floor*A.sum()):best=d;move=(i,b,None)
   for k in range(i+1,N):
    b=c[k]
    if a==b:continue
    d=neighbors[i,b]-neighbors[i,a]+neighbors[k,a]-neighbors[k,b]-2*G[i,k]
    if d<=best:continue
    q2=q.copy();q2[a]+=A[k]-A[i];q2[b]+=A[i]-A[k];s2=s+A[i]*(S[i,b]-S[i,a])+A[k]*(S[k,a]-S[k,b])
    if np.abs(q2-T).sum()<=15+1e-8 and (floor is None or s2>=floor*A.sum()):best=d;move=(i,b,k)
  if move is None:break
  i,b,k=move
  if k is not None:c[k]=c[i]
  c[i]=b
 return c

rows=[]
alloc=[]
df=pd.read_csv(R/"economics_allocations.csv");df=df[df.scenario=="historical"]
for _,r in df.iterrows():
 c=np.searchsorted(active+1,r.filter(regex=r"^parcel_").to_numpy(dtype=int));before=metrics(c);assert before["error_ha"]<=.15
 t=time.perf_counter();after_c=refine(c,before["suitability"]-1e-10);elapsed=time.perf_counter()-t;after=metrics(after_c);assert after["error_ha"]<=.150001 and after["suitability"]>=before["suitability"]-1e-8 and after["same_edge"]>=before["same_edge"]-1e-8
 rows.append(dict(seed=int(r.seed),seconds=elapsed,**{"before_"+k:v for k,v in before.items()},**{"after_"+k:v for k,v in after.items()}));alloc.append([int(r.seed),*(active[after_c]+1)])
pd.DataFrame(rows).to_csv(O/"paired_refinement.csv",index=False);pd.DataFrame(alloc,columns=["seed",*[f"parcel_{i+1}" for i in range(N)]]).to_csv(O/"paired_allocations.csv",index=False)
d=pd.DataFrame(rows);print(d.mean().to_string());print("improved adjusted",(d.after_adjusted_edge>d.before_adjusted_edge+1e-10).sum());print("improved raw",(d.after_same_edge>d.before_same_edge+1e-10).sum());print("delta range",(d.after_adjusted_edge-d.before_adjusted_edge).min(),(d.after_adjusted_edge-d.before_adjusted_edge).max())
