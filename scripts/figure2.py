from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
import argparse
parser=argparse.ArgumentParser(description="Reproduce approved figure from public aggregate summaries.")
parser.add_argument("--input-dir",type=Path,required=True)
parser.add_argument("--output-dir",type=Path,required=True)
args=parser.parse_args()
args.output_dir.mkdir(parents=True,exist_ok=True)
w=args.output_dir; out=w
c=pd.read_csv(args.input_dir/'predictive_interval_coverage.csv')
b=pd.read_csv(args.input_dir/'cluster_bootstrap_intervals.csv')
assert c.loc[(c.scope=='overall')&(c.threshold_group=='all'),'n'].iloc[0]==466
names={'ALL':'Overall','amoxicillin-clavulanic acid':'Amoxicillin–clavulanic acid','piperacillin-tazobactam':'Piperacillin–tazobactam','trimethoprim-sulfamethoxazole':'Trimethoprim–sulfamethoxazole'}
def lab(a):return names.get(a,a.capitalize())
ab=['ALL']+sorted(c.loc[c.scope=='antibiotic','antibiotic'].unique())
t=c.loc[c.threshold_group.eq('all')].set_index('antibiotic').loc[ab].copy()
t['lwr']=t.coverage_wilson_lower95
t['upr']=t.coverage_wilson_upper95
po=b.loc[b.subset.eq('all_466')&b.metric.eq('within95')].iloc[0]
t.loc['ALL','lwr']=po.lower95
t.loc['ALL','upr']=po.upper95
assert np.isclose(t.loc['ALL','coverage95'],po.estimate)
assert np.allclose(t.n_within95/t.n,t.coverage95)
assert (t.lwr<=t.coverage95+1e-12).all() and (t.upr>=t.coverage95-1e-12).all()
u=c.loc[c.scope.eq('overall')&c.threshold_group.ne('all')].set_index('threshold_group').loc[['does_not_exceed_threshold','exceeds_threshold']]
assert u.n.sum()==466 and np.allclose(u.n_within95/u.n,u.coverage95)
plt.rcParams.update({'font.family':'Liberation Serif','font.size':10.5,'axes.labelsize':10.5,'axes.titlesize':11,'xtick.labelsize':9.5,'ytick.labelsize':10,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','figure.facecolor':'white','pdf.fonttype':42})
fig=plt.figure(figsize=(7.60,5.55))
gs=fig.add_gridspec(2,1,height_ratios=[4.8,1],left=.405,right=.875,top=.90,bottom=.10,hspace=.53)
ax=fig.add_subplot(gs[0]); ax2=fig.add_subplot(gs[1],sharex=ax)
for axis in (ax,ax2):
 axis.set_xlim(38,103)
 axis.set_xticks([40,50,60,70,80,90,100])
 axis.grid(axis='x',color='.9',lw=.6)
 axis.set_axisbelow(True)
 axis.axvline(95,color='.2',linestyle=':',lw=1.2)
 axis.tick_params(axis='y',length=0,pad=7)
 axis.spines['left'].set_visible(False)
 axis.spines['bottom'].set_color('.35')
 # values in independent right-hand column
 axis.plot([1.018,1.018],[0,1],transform=axis.transAxes,color='.85',lw=.6,clip_on=False)
ax.set_title('A  Overall and antibiotic-specific coverage',loc='left',fontweight='bold',pad=14)
ax.set_yticks(range(len(t)),[f'{lab(a)}  ({int(n)})' for a,n in zip(t.index,t.n)])
ax.set_ylim(len(t)-.45,-.65)
ax.tick_params(axis='x',labelbottom=True)
ax.set_xlabel('Observed coverage of 95% predictive intervals (%)',labelpad=6)
# whitespace separator after pooled
ax.axhline(.5,color='.82',lw=.65,zorder=0)
for j,(a,row) in enumerate(t.iterrows()):
 v,l,r=np.array([row.coverage95,row.lwr,row.upr])*100
 ax.errorbar(v,j,xerr=np.array([[v-l],[r-v]]).clip(0),fmt='D' if a=='ALL' else 'o',ms=5.4 if a=='ALL' else 4.8,color='black',ecolor='.22',elinewidth=1.15,capsize=2.7,capthick=.95,zorder=3)
 ax.text(1.045,j,f'{v:.1f}%',transform=ax.get_yaxis_transform(),ha='left',va='center',fontweight='bold' if a=='ALL' else 'normal',fontsize=10,clip_on=False)
ax.text(95,-.88,'95%',ha='center',va='bottom',fontsize=9,clip_on=False)
ax.text(1.045,-.88,'Coverage',transform=ax.get_yaxis_transform(),ha='left',va='bottom',fontsize=9,clip_on=False)
ax2.set_title('B  Coverage by observed threshold exceedance',loc='left',fontweight='bold',pad=8)
ax2.set_yticks([0,1],[f'Did not exceed threshold  ({int(u.n.iloc[0])})',f'Exceeded threshold  ({int(u.n.iloc[1])})'])
ax2.set_ylim(1.5,-.5)
for j,row in enumerate(u.itertuples()):
 v=row.coverage95*100
 ax2.plot(v,j,marker='o',ms=5.5,mfc='black',mec='black',ls='none')
 ax2.text(1.045,j,f'{v:.1f}%',transform=ax2.get_yaxis_transform(),ha='left',va='center',fontsize=10,clip_on=False)
ax2.set_xlabel('Observed coverage of 95% predictive intervals (%)',labelpad=6)
f=out/'Figure_2_BMCN_Coverage_Dot_Whisker_Grayscale.png'
fig.savefig(f,dpi=600,bbox_inches='tight',pad_inches=.13,facecolor='white')
fig.savefig(w/'Figure_2_BMCN_Coverage_Dot_Whisker_Grayscale.pdf',bbox_inches='tight',pad_inches=.13,facecolor='white')
plt.close(fig)
im=Image.open(f).convert('RGB');arr=np.array(im)
assert np.array_equal(arr[:,:,0],arr[:,:,1]) and np.array_equal(arr[:,:,1],arr[:,:,2])
print(f.name,im.size,'QC passed; all values reproduced.')
im.thumbnail((1150,1150));im.save(w/'Figure_2_BMCN_Coverage_Dot_Whisker_Grayscale_preview.png')
