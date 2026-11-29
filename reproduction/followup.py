"""Paired 100-seed experiment, with common evaluation network and last-50-state means."""
import csv, numpy as np
from pathlib import Path
from numba import njit
from reproduce import VBRng, run as reference, load
R=Path(__file__).parent
@njit
def fast(A,S,W,T,E,state,copy,threshold,mode=0,tol=0.):
    n,J=S.shape; c=np.argmax(np.where(T.reshape(1,J)>0,S,-1),axis=1) if False else np.zeros(n,np.int64)
    a=np.zeros(n,np.int64); H=np.empty((400,n),np.int64)
    for i in range(n):
        best=-1
        for j in range(J):
            if T[j]>0 and S[i,j]>best: best=S[i,j];c[i]=j
        a[i]=best
    for t in range(400):
        totals=np.zeros(J,np.int64); src=np.full(J,-1,np.int64)
        for i in range(n):
            j=c[i]; totals[j]=round(totals[j]+A[i])
            if src[j]<0 or a[i]<a[src[j]]:src[j]=i
        exact=np.zeros(J)
        for i in range(n): exact[c[i]]+=A[i]
        if mode==1 and np.abs(exact-T).sum()<=tol:
            H[t:]=c+1; break
        best=0.;source=-1;crop=-1
        for j in range(J):
            if src[j]>=0 and totals[j]>T[j]:
                state=(1140671485*state+12820163)&0xffffff
                ratio=float(np.float32((state/16777216.)*totals[j]))/(T[j]+1)
                if ratio>best:best=ratio;source=src[j];crop=j
        donor=-1;best=0.
        if source>=0:
            for k in range(n):
                if c[k]!=crop and W[source,k]>threshold:
                    state=(1140671485*state+12820163)&0xffffff
                    val=W[source,k]*(state/16777216.)*A[k]*a[k]*E[c[k]]
                    j=c[k];x=A[source]
                    delta=abs(exact[crop]-x-T[crop])+abs(exact[j]+x-T[j])-abs(exact[crop]-T[crop])-abs(exact[j]-T[j])
                    if val>best and (mode!=2 or delta < -1e-9):best=val;donor=k
        if donor>=0:
            c[source]=c[donor];a[source]=a[donor] if copy else S[source,c[source]]
        H[t]=c+1
    return H

def main():
    z=np.load(R/"private_inputs.npz");A,S,W,T,E,H,seed=[z[k] for k in ["area","suitability","connectivity","target","economic","history","seed"]]
    ii,kk=np.where(np.triu(W>.04,1));ww=W[ii,kk];ids=np.arange(len(A));active=np.flatnonzero(T>0);N=len(A)
    def evaluate(h):
        c=h[-50:]-1; areas=np.stack([(c==j)@A for j in active],axis=1);err=np.abs(areas-T[active]).sum(1)/100
        a=S[ids,c];suit=(a*A).sum(1)/A.sum();util=(a*A*E[c]).sum(1)
        eq=c[:,ii]==c[:,kk];p=eq.mean(1);pw=(eq*ww).sum(1)/ww.sum()
        n=np.stack([(c==j).sum(1) for j in active],axis=1);pe=(n*(n-1)).sum(1)/(N*(N-1))
        adj=(p-pe)/(1-pe);adjw=(pw-pe)/(1-pe);change=(h[-50:]!=h[-51:-1]).sum(1)
        return [x.mean() for x in [err,suit,util,p,pw,adj,adjw,change]]
    import pandas as pd
    from scipy.optimize import milp, Bounds, LinearConstraint
    cols=['error_ha','suitability','economic_index','same_edge','weighted_edge','adjusted_edge','adjusted_weighted','changed_parcels']
    records=[]
    for name,mode,tol in [('revised',0,0),('stop_010',1,10),('stop_015',1,15),('stop_020',1,20),('strict_decrease',2,0)]:
        for k in range(1,101):
            h=fast(A,S,W,T,E,VBRng(k).state,False,.04,mode,tol)
            records.append([name,k,*evaluate(h),int(np.all(h[-50:]==h[-1])),int(np.abs(np.bincount(h[-1]-1,weights=A,minlength=len(T))-T).sum()<=tol+1e-9) if mode==1 else -1])
        print(name,flush=True)
    df=pd.DataFrame(records,columns=['variant','seed',*cols,'stable_last50','tolerance_met']);df.to_csv(R/'stability_runs.csv',index=False);summary=df.groupby('variant').mean(numeric_only=True).drop(columns='seed');summary.to_csv(R/'stability_summary.csv');print(summary.to_string(),flush=True)
    old=pd.read_csv(R/'main_runs.csv').query('variant=="revised" and threshold==0.04');assert np.allclose(old[cols],df.query('variant=="revised"')[cols])
    J=len(active); n=N*J; m=n+J; B=np.zeros((N+2*J+1,m));lo=np.full(len(B),-np.inf);hi=np.full(len(B),np.inf)
    for i in range(N):B[i,i*J:(i+1)*J]=1;lo[i]=hi[i]=1
    for j in range(J):
        B[N+2*j,j:n:J]=A;B[N+2*j,n+j]=-1;hi[N+2*j]=T[active[j]]
        B[N+2*j+1,j:n:J]=-A;B[N+2*j+1,n+j]=-1;hi[N+2*j+1]=-T[active[j]]
    B[-1,n:]=1;hi[-1]=10
    bounds=Bounds(np.zeros(m),np.r_[np.ones(n),np.full(J,np.inf)]);integ=np.r_[np.ones(n),np.zeros(J)]
    rows=[];alloc=[]
    for name,score in [('suitability_MILP',A[:,None]*S[:,active]),('economic_MILP',A[:,None]*S[:,active]*E[active])]:
        res=milp(np.r_[-score.ravel(),np.zeros(J)],integrality=integ,bounds=bounds,constraints=LinearConstraint(B,lo,hi),options={'time_limit':10,'mip_rel_gap':1e-5})
        print(name,res.message,flush=True)
        if res.x is not None:
            c=active[np.argmax(res.x[:n].reshape(N,J),axis=1)]+1;h=np.tile(c,(400,1));v=evaluate(h);assert v[0]<=.100001
            rows.append([name,res.status,getattr(res,'mip_gap',np.nan),*v]);alloc.append(c)
    pd.DataFrame(rows,columns=['variant','solver_status','mip_gap',*cols]).to_csv(R/'optimization_benchmark.csv',index=False);pd.DataFrame(np.array(alloc).T,columns=[r[0] for r in rows]).to_csv(R/'optimization_allocations.csv',index=False)
if __name__=='__main__':main()
