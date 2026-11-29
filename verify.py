from pathlib import Path
import sys,json,numpy as np,pandas as pd
R=Path(__file__).resolve().parent; D=R/'reproduction'; sys.path.insert(0,str(D))
from reproduce import run,load
z=np.load(D/'private_inputs.npz',allow_pickle=False)
A,S,W,T,E,H,seed=[z[k] for k in ['area','suitability','connectivity','target','economic','history','seed']];seed=int(seed)
initial,P,_,_=run(A,S,W,T,E,seed);assert np.array_equal(P,H)
assert np.array_equal(P,np.loadtxt(D/'reproduced_history.csv',delimiter=',',dtype=int))
assert np.array_equal(initial,np.loadtxt(D/'initial_allocation.csv',dtype=int))
active=np.flatnonzero(T>0); ii,kk=np.where(np.triu(W>.04,1)); ww=W[ii,kk]; N=len(A)
def metric(c):
 c=np.asarray(c,dtype=int)-1; assert np.isin(c,active).all()
 q=np.bincount(c,weights=A,minlength=len(T)); n=np.bincount(c,minlength=len(T)); p0=(n*(n-1)).sum()/(N*(N-1)); same=c[ii]==c[kk]; p=same.mean(); pw=same@ww/ww.sum(); s=S[np.arange(N),c]
 return np.array([abs(q-T).sum()/100,np.average(s,weights=A),np.sum(A*s*E[c]),p,(p-p0)/(1-p0),pw,(pw-p0)/(1-p0)])
cols=['error_ha','suitability','economic_index','same_edge','adjusted_edge','weighted_edge','adjusted_weighted']
b=pd.read_csv(D/'economics_allocations.csv').query('scenario=="historical"').set_index('seed'); a=pd.read_csv(R/'spatial_extra/paired_allocations.csv').set_index('seed'); t=pd.read_csv(R/'spatial_extra/paired_refinement.csv').set_index('seed');assert len(t)==100 and set(t.index)==set(a.index)==set(b.index)
for seed in t.index:
 for prefix,df in [('before',b),('after',a)]:
  v=metric(df.loc[seed].filter(regex='^parcel_')); assert np.allclose(v,t.loc[seed,[prefix+'_'+c for c in cols]].astype(float),rtol=1e-10,atol=1e-8),(seed,prefix)
assert (t.after_error_ha<=.150001).all();assert (t.after_suitability>=t.before_suitability-1e-8).all();assert (t.after_adjusted_edge>t.before_adjusted_edge).all()
report={'legacy_cells_matched':int((P==H).sum()),'legacy_cells_total':int(H.size),'paired_cases_verified':len(t),'paired_all_area_feasible':True,'paired_all_suitability_preserved':True,'paired_all_adjusted_connectivity_improved':True,'paired_before_mean':float(t.before_adjusted_edge.mean()),'paired_after_mean':float(t.after_adjusted_edge.mean()),'scope':'Replayed historical trajectory from distributed frozen inputs (not original workbook extraction) and independently recomputed metrics for archived paired allocations; not full independent rerun of all ABM/MILP experiments.'}
print(json.dumps(report,indent=2)); (R/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
