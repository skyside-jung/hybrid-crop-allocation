from pathlib import Path
import zipfile, tempfile
import geopandas as gpd, pandas as pd, numpy as np, openpyxl
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
R=Path(__file__).resolve().parent; D=R/'reproduction'; F=R/'figures'; F.mkdir(exist_ok=True)
src=gpd.read_file(R/'context_polygons_148.gpkg')
p=gpd.read_file(R/'study_parcels_110.gpkg').sort_values('agent').reset_index(drop=True)
assert len(src)==148 and p.agent.tolist()==list(range(1,111))
init=np.loadtxt(D/'initial_allocation.csv',dtype=int); h=np.loadtxt(D/'archived_history.csv',dtype=int,delimiter=','); opt=pd.read_csv(D/'optimization_allocations_015.csv'); econ=pd.read_csv(D/'economics_allocations.csv'); er=pd.read_csv(D/'economics_runs.csv')
assert h.shape==(400,110)
p['initial']=init;p['legacy_399']=h[-1]
# Same predetermined confirmation seed in every scenario; not cherry-picked.
seed=101
for sc in econ.scenario.unique():
    rr=econ[(econ.scenario==sc)&(econ.seed==seed)];assert len(rr)==1
    p[sc]=rr.filter(regex=r'^parcel_').to_numpy()[0].astype(int)
for c in opt:p[c]=opt[c].to_numpy()
# Geometry and crosswalk are supplied as separate inputs.
# Retain original CRS to avoid unverified datum conversion.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'pdf.fonttype':42})
colors={5:'#55A69A',11:'#E9AB55',18:'#C75450'}; names={5:'Apple',11:'Perilla',18:'Pepper code'}
x0,y0,x1,y1=src.total_bounds; dx=x1-x0;dy=y1-y0
print('bounds',src.total_bounds,'geometry area',p.area.sum(),'attributes area',p.Shape_Area.sum())
def panel(ax,col,title):
    src.plot(ax=ax,color='#eeeeee',edgecolor='#bcbcbc',linewidth=.3)
    p.plot(ax=ax,color='#777777' if col is None else p[col].map(colors),edgecolor='white',linewidth=.45)
    ax.set(xlim=(x0-.05*dx,x1+.05*dx),ylim=(y0-.05*dy,y1+.05*dy),aspect='equal');ax.set_axis_off();ax.set_title(title,pad=5)
def scale(ax):
    x=x0+.03*dx;y=y0-.015*dy;ax.plot([x,x+100],[y,y],color='black',lw=2);ax.text(x+50,y+dy*.016,'100 m',ha='center',fontsize=8)
    x=x1-.025*dx;y=y1-.08*dy;ax.annotate('N',xy=(x,y+dy*.065),xytext=(x,y),ha='center',va='center',arrowprops=dict(arrowstyle='-|>',lw=.9))
def save(fig,n):
    fig.savefig(F/f'figure_{n}.png',dpi=350,bbox_inches='tight',facecolor='white');fig.savefig(F/f'figure_{n}.pdf',bbox_inches='tight');plt.close(fig)
def maps(n,cols,titles):
    fig,axs=plt.subplots(1,len(cols),figsize=(2.65*len(cols),4.25));axs=np.atleast_1d(axs)
    for ax,c,t in zip(axs,cols,titles):panel(ax,c,t)
    scale(axs[0]);fig.legend(handles=[Patch(facecolor=colors[k],label=names[k]) for k in colors]+[Patch(facecolor='#eeeeee',edgecolor='#bcbcbc',label='Outside sample')],loc='lower center',ncol=4,frameon=False,fontsize=8);fig.subplots_adjust(bottom=.12,wspace=.08);save(fig,n)
fig,ax=plt.subplots(figsize=(4.6,5));panel(ax,None,'Okcheon County, South Korea');scale(ax);fig.legend(handles=[Patch(facecolor='#777777',label='Simulation parcels (110)'),Patch(facecolor='#eeeeee',edgecolor='#bcbcbc',label='Other polygons (38)')],loc='lower center',ncol=2,frameon=False,fontsize=8);fig.subplots_adjust(bottom=.1);save(fig,1)
maps(2,['initial','legacy_399'],['(a) Initialization','(b) Legacy, record 399'])
# Figure 3 area trajectories from stored records
fig,ax=plt.subplots(figsize=(7,3.5)); A=p.model_area_a.to_numpy()/100
for k,t in zip(colors,[5.972505,7.678935,3.41286]):
    ax.plot(np.arange(400),(h==k)@A,color=colors[k],label=names[k]);ax.axhline(t,color=colors[k],ls='--',lw=.9)
ax.set(xlabel='Recorded iteration',ylabel='Assigned area (ha)',xlim=(0,399));ax.legend(frameon=False,ncol=3);ax.spines[['right','top']].set_visible(False);fig.tight_layout();save(fig,3)
maps(4,['suitability_MILP','economic_MILP','historical'],['(a) Suitability MILP','(b) Economic MILP','(c) Stabilized ABM\n(seed 101)'])
maps(5,['historical','2025_income_operating','2025_gross_production'],['(a) Historical','(b) 2025 income /\noperating cost','(c) 2025 gross /\nproduction cost'])
print(er[er.seed==seed].to_string(index=False))
