"""Paired 100-seed experiment, with common evaluation network and last-50-state means."""
import csv, numpy as np
from pathlib import Path
from numba import njit
from reproduce import VBRng, run as reference, load
R=Path(__file__).parent
@njit
def fast(A,S,W,T,E,state,copy,threshold):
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
                    if val>best:best=val;donor=k
        if donor>=0:
            c[source]=c[donor];a[source]=a[donor] if copy else S[source,c[source]]
        H[t]=c+1
    return H

def main():
    z=np.load(R/'private_inputs.npz');A,S,W,T,E,H,seed=[z[k] for k in ['area','suitability','connectivity','target','economic','history','seed']]
    paths=list(R.parent.glob('reverse*.xlsm'))
    if paths:
        for x,y in zip([A,S,W,T,E,H,seed],load(paths[0])):assert np.array_equal(x,y)
    def run(w,e,k,copy,th):return fast(A,S,w,T,e,VBRng(k).state,copy,th)
    assert np.array_equal(run(W,E,int(seed),True,.04),H)
    for k in [1,2,17,100]:
        for copy in [True,False]:assert np.array_equal(run(W,E,k,copy,.04),reference(A,S,W,T,E,k,copy_adapt=copy)[1])
    print('44,000 archived cells and 8 reference runs match',flush=True)
    ii,kk=np.where(np.triu(W>.04,1));ww=W[ii,kk];ids=np.arange(len(A));active=np.flatnonzero(T>0);N=len(A)
    def evaluate(h):
        c=h[-50:]-1; areas=np.stack([(c==j)@A for j in active],axis=1);err=np.abs(areas-T[active]).sum(1)/100
        a=S[ids,c];suit=(a*A).sum(1)/A.sum();util=(a*A*E[c]).sum(1)
        eq=c[:,ii]==c[:,kk];p=eq.mean(1);pw=(eq*ww).sum(1)/ww.sum()
        n=np.stack([(c==j).sum(1) for j in active],axis=1);pe=(n*(n-1)).sum(1)/(N*(N-1))
        adj=(p-pe)/(1-pe);adjw=(pw-pe)/(1-pe);change=(h[-50:]!=h[-51:-1]).sum(1)
        return [x.mean() for x in [err,suit,util,p,pw,adj,adjw,change]]
    variants=[('legacy',W,E,True,.04),('revised',W,E,False,.04),('no_distance',np.ones_like(W),E,True,.04),('uniform_edges',(W>.04).astype(float),E,True,.04),('no_economic',W,np.ones_like(E),True,.04)]+[(name,W,E,copy,th) for name,copy in [('legacy',True),('revised',False)] for th in [.01,.02,.03,.06,.10]]
    cols=['error_ha','suitability','economic_index','same_edge','weighted_edge','adjusted_edge','adjusted_weighted','changed_parcels'];records=[];groups={}
    for name,w,e,copy,th in variants:
        vals=np.array([evaluate(run(w,e,k,copy,th)) for k in range(1,101)]);groups[name,th]=vals;records.extend([[name,th,k,*v] for k,v in enumerate(vals,1)]);print(name,th,vals.mean(0),flush=True)
    def write(name,head,rows):
        with open(R/name,'w',newline='') as f:w=csv.writer(f);w.writerow(head);w.writerows(rows)
    write('main_runs.csv',['variant','threshold','seed',*cols],records)
    write('main_summary.csv',['variant','threshold','n',*[c+'_'+s for c in cols for s in ['mean','sd']]],[[n,t,len(v),*np.column_stack([v.mean(0),v.std(0,ddof=1)]).ravel()] for (n,t),v in groups.items()])
    d=groups['revised',.04]-groups['legacy',.04];rng=np.random.default_rng(20261129);b=d[rng.integers(0,100,(10000,100))].mean(1)
    write('paired_effects.csv',['metric','difference','ci_low','ci_high'],[[c,m,l,u] for c,m,l,u in zip(cols,d.mean(0),*np.quantile(b,[.025,.975],axis=0))]);print('done',len(records),flush=True)
if __name__=='__main__':main()
