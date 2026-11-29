from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
root=Path(__file__).resolve().parent
D=pd.read_csv(root/'spatial_extra'/'paired_refinement.csv').sort_values('seed')
assert len(D)==100 and D.seed.is_unique
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,axs=plt.subplots(1,3,figsize=(10.8,4.0),layout='constrained')
rng=np.random.default_rng(101)
j=rng.uniform(-.085,.085,len(D))
for ax,k,title,ylabel,lim,fmt in zip(axs,['adjusted_edge','suitability','error_ha'],['(a) Spatial connectivity','(b) Land suitability','(c) Target-area error'],['Adjusted connectivity','Suitability score','Total absolute error (ha)'],[(.23,.46),(78.32,78.63),(0,.165)],['.4f','.4f','.4f']):
    b=D['before_'+k].to_numpy(); a=D['after_'+k].to_numpy()
    ax.set_axisbelow(True); ax.grid(axis='y',alpha=.2)
    for x,y,z in zip(j,b,a): ax.plot([1+x,2+x],[y,z],color='0.55',alpha=.19,lw=.5,zorder=1)
    bp=ax.boxplot([b,a],positions=[1,2],widths=.42,patch_artist=True,showfliers=False,medianprops={'color':'black','linewidth':1.2},boxprops={'linewidth':.8},whiskerprops={'linewidth':.8},capprops={'linewidth':.8})
    for p,c in zip(bp['boxes'],['#4C78A8','#D97732']): p.set_facecolor(c); p.set_alpha(.25)
    for pos,v,c in [(1,b,'#4C78A8'),(2,a,'#D97732')]: ax.scatter(pos+j,v,s=9,c=c,alpha=.65,linewidths=0,zorder=3)
    ax.set(title=title,ylabel=ylabel,xlim=(.55,2.45),ylim=lim,xticks=[1,2],xticklabels=['ABM','Hybrid'])
    ax.title.set_fontweight('bold'); ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.text(.5,-.13,f'Mean: {b.mean():{fmt}} → {a.mean():{fmt}}',transform=ax.transAxes,ha='center',va='top',fontsize=8)
    if k=='error_ha':
        ax.axhline(.15,color='0.25',ls='--',lw=1); ax.text(.58,.153,'Tolerance = 0.15 ha',fontsize=7.5,va='bottom')
fig.savefig(root/'figures/figure_7.pdf',bbox_inches='tight');fig.savefig(root/'figures/figure_7.png',dpi=400,bbox_inches='tight')
