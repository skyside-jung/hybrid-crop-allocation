"""Verify exact replay and analyze archived and exploratory model variants."""
import csv,json,argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reproduce import run,metrics
R=Path(__file__).parent
names=['target_error_are','true_suitability','economic_utility_index','same_crop_edge_fraction','weighted_same_crop_edge_fraction','random_label_expectation','adjusted_edge_fraction','adjusted_weighted_edge_fraction']
def write(name,header,rows):
 with (R/name).open('w',newline='',encoding='utf-8') as f:
  w=csv.writer(f);w.writerow(header);w.writerows(rows)
def evaluate(c,A,S,W,T,E):
 m=metrics(c,A,S,W,T,E,.04);n=np.bincount(c-1,minlength=len(T));p=np.sum(n*(n-1))/(len(c)*(len(c)-1));return [*m,p,(m[3]-p)/(1-p),(m[4]-p)/(1-p)]
def main():
 p=argparse.ArgumentParser();p.add_argument('--seeds',type=int,default=10);args=p.parse_args()
 z=np.load(R/'private_inputs.npz');A,S,W,T,E,H,seed=[z[k] for k in ['area','suitability','connectivity','target','economic','history','seed']];seed=int(seed)
 init,P,events,a=run(A,S,W,T,E,seed);assert np.array_equal(P,H)
 crops=np.flatnonzero(T>0);labels=['Apple','Perilla','Pepper'];states=np.vstack([init,H]);rows=[]
 for i,c in enumerate(states):
  n=np.bincount(c-1,minlength=len(T));area=np.bincount(c-1,weights=A,minlength=len(T));rows.append([i-1,0 if i==0 else np.count_nonzero(c!=states[i-1]),*n[crops],*area[crops],*evaluate(c,A,S,W,T,E)])
 write('temporal_metrics.csv',['recorded_iteration','changed_parcels','apple_n','perilla_n','pepper_n','apple_area_are','perilla_area_are','pepper_area_are',*names],rows)
 write('transition_trace.csv',['recorded_iteration','reallocated_agent','donor_agent'],events)
 write('reproduction_comparison.csv',['recorded_iteration','matched_parcels','mismatched_parcels'],[[t,int(np.sum(P[t]==H[t])),int(np.sum(P[t]!=H[t]))] for t in range(len(H))])
 write('crop_area_summary.csv',['crop','code','target_ha','true_initial_ha','record0_ha','record399_ha','economic_coefficient'],[[lab,int(j+1),T[j]/100,*[np.sum(A[c==j+1])/100 for c in [init,H[0],H[-1]]],E[j]] for j,lab in zip(crops,labels)])
 write('key_metrics.csv',['state',*names],[[s,*evaluate(c,A,S,W,T,E)] for s,c in [('pre-update initialization',init),('record 0',H[0]),('record 399',H[-1])]])
 tail=len(H)-2
 while tail>0 and np.array_equal(H[tail-1],H[tail+1]):tail-=1
 report={'recorded_states':len(H),'parcels':len(A),'matched_cells':int(np.sum(P==H)),'total_cells':int(H.size),'seed':seed,'initial_differs_from_record0':int(np.sum(init!=H[0])),'period2_tail_start_record':tail,'period2_switching_agent':(np.flatnonzero(H[-2]!=H[-1])+1).tolist(),'inherited_suitability_mismatch_at_final':int(np.count_nonzero(a!=S[np.arange(len(A)),H[-1]-1])),'eligible_undirected_edges':int(np.sum(np.triu(W>.04,1))),'total_area_are':float(A.sum())}
 (R/'validation.json').write_text(json.dumps(report,indent=2));print(report,flush=True)
 x=np.array(rows,dtype=float)
 plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
 fig,ax=plt.subplots(figsize=(7,3.8));ax.plot(x[:,0],x[:,8]/100);ax.set(xlabel='Recorded iteration (-1 = initialization)',ylabel='Absolute target-area error (ha)');fig.tight_layout();fig.savefig(R/'target_area_error.png',dpi=300);plt.close(fig)
 fig,ax=plt.subplots(figsize=(7,3.8))
 for j,lab in enumerate(labels):
  line,=ax.plot(x[:,0],x[:,5+j]/100,label=lab);ax.axhline(T[crops[j]]/100,ls='--',color=line.get_color(),alpha=.65)
 ax.set(xlabel='Recorded iteration (-1 = initialization)',ylabel='Allocated area (ha)');ax.legend();fig.tight_layout();fig.savefig(R/'crop_area_evolution.png',dpi=300);plt.close(fig)
 fig,ax=plt.subplots(figsize=(7,3.8));ax.plot(x[:,0],x[:,11],label='Same-crop edge fraction');ax.plot(x[:,0],x[:,13],label='Random-label expectation');ax.plot(x[:,0],x[:,14],label='Composition-adjusted fraction');ax.set(xlabel='Recorded iteration (-1 = initialization)',ylabel='Spatial association');ax.legend();fig.tight_layout();fig.savefig(R/'spatial_association.png',dpi=300);plt.close(fig)
 for mat,name,lab in [(W,'connectivity_matrix','Connectivity weight'),(S,'suitability_matrix','Suitability score')]:
  fig,ax=plt.subplots(figsize=(5.8,4.5));im=ax.imshow(mat,aspect='auto');fig.colorbar(im,ax=ax,label=lab);ax.set(xlabel='Agent index (0-based)' if name.startswith('connect') else 'Crop index (0-based)',ylabel='Agent index (0-based)');fig.tight_layout();fig.savefig(R/(name+'.png'),dpi=300);plt.close(fig)
 variants=[('legacy',W,E,True),('no_distance',np.ones_like(W),E,True),('uniform_eligible_edges',(W>.04).astype(float),E,True),('no_economic_weight',W,np.ones_like(E),True),('recompute_local_suitability',W,E,False)]
 records=[]
 for name,w,e,copy in variants:
  for k in range(1,args.seeds+1):
   _,pp,_,_=run(A,S,w,T,e,k,copy_adapt=copy);records.append([name,k,*evaluate(pp[-1],A,S,W,T,E)])
  print('completed',name,flush=True)
 write('exploratory_ablation_runs.csv',['variant','seed',*names],records)
 summary=[]
 for name,*_ in variants:
  v=np.array([r[2:] for r in records if r[0]==name]);summary.append([name,len(v),*[x for pair in zip(v.mean(axis=0),v.std(axis=0,ddof=1)) for x in pair]])
 write('exploratory_ablation_summary.csv',['variant','n_seeds',*[x+'_'+s for x in names for s in ['mean','sd']]],summary)
if __name__=='__main__':main()
