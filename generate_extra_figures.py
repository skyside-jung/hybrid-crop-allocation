"""Regenerate scientific content of Figure 6 (layout may differ from archived artwork)."""
from pathlib import Path
import numpy as np,pandas as pd,geopandas as gpd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
R=Path(__file__).resolve().parent; F=R/'figures'; D=R/'spatial_extra'; p=gpd.read_file(R/'study_parcels_110.gpkg').sort_values('agent'); a=pd.read_csv(D/'spatial_allocations.csv'); b=pd.read_csv(D/'paired_allocations.csv').set_index('seed'); t=pd.read_csv(D/'paired_refinement.csv'); colors={5:'#55A69A',11:'#E9AB55',18:'#C75450'}
assert len(p)==len(a)==110 and p.agent.tolist()==list(range(1,111))
fig,axs=plt.subplots(1,4,figsize=(10.6,4.25)); x0,y0,x1,y1=p.total_bounds
for ax,c,title in zip(axs,[a.historical,a.spatial_local,a.spatial_suitability_local,b.loc[101].filter(regex='^parcel_')],['(a) ABM, seed 101','(b) Spatial search','(c) Suitability constrained','(d) Hybrid, seed 101']):
 p.plot(ax=ax,color=pd.Series(np.asarray(c)).map(colors).tolist(),edgecolor='white',linewidth=.45);ax.set(xlim=(x0-20,x1+20),ylim=(y0-20,y1+20),aspect='equal');ax.set_axis_off();ax.set_title(title,fontsize=9)
fig.legend(handles=[Patch(facecolor=colors[k],label=n) for k,n in [(5,'Apple'),(11,'Perilla'),(18,'Pepper code')]],loc='lower center',ncol=3,frameon=False);fig.subplots_adjust(bottom=.12,wspace=.05)
for ext in ['png','pdf']:fig.savefig(F/f'figure_6_regenerated.{ext}',dpi=350,bbox_inches='tight')
plt.close(fig)
