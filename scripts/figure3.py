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
pooled=pd.read_csv(args.input_dir/'probability_performance.csv').query("scope=='overall'").iloc[0]
antibiotics=pd.read_csv(args.input_dir/'antibiotic_brier_changes.csv')
b=pd.read_csv(args.input_dir/'cluster_bootstrap_intervals.csv')
ab=['ALL']+sorted(antibiotics.antibiotic.unique())
s=pd.concat([pd.DataFrame([dict(pooled,antibiotic='ALL')]),antibiotics],ignore_index=True).set_index('antibiotic').loc[ab]
assert pooled.n_tested==466 and pooled.n_exceeds_r==94 and antibiotics.n_tested.sum()==466
names={'ALL':'Overall','amoxicillin-clavulanic acid':'Amoxicillin–clavulanic acid','piperacillin-tazobactam':'Piperacillin–tazobactam','trimethoprim-sulfamethoxazole':'Trimethoprim–sulfamethoxazole'}
def name(a):return names.get(a,a.capitalize())
overall=s.loc['ALL']; ci=b.loc[b.subset.eq('all_466')&b.metric.eq('delta_brier')].iloc[0]
assert np.isclose(ci.estimate,overall.brier_change_deployment_minus_raw,atol=1e-12,rtol=0)
plt.rcParams.update({'font.family':'Liberation Serif','font.size':10.5,'axes.labelsize':10.5,'axes.titlesize':11,'xtick.labelsize':9.5,'ytick.labelsize':10,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,'savefig.facecolor':'white','figure.facecolor':'white','pdf.fonttype':42})
fig=plt.figure(figsize=(7.75,6.65))
ax=fig.add_axes([.415,.52,.44,.38])
ax2=fig.add_axes([.23,.12,.60,.27])
# A: paired Brier difference as observed, CI only for pooled original cluster bootstrap.
ax.set_title('A  Change in Brier score after recalibration',loc='left',fontweight='bold',pad=22)
ax.axvline(0,color='.15',linestyle=':',linewidth=1.3,zorder=2)
ax.set_xlim(-.255,.151);ax.set_xticks([-.2,-.1,0,.1]);ax.set_xticklabels(['−0.2','−0.1','0','+0.1'])
ax.set_ylim(len(ab)-.45,-.6)
ax.set_yticks(range(len(ab)),[f'{name(a)}  ({int(n)})' for a,n in zip(ab,s.n_tested)])
ax.tick_params(axis='y',length=0,pad=7);ax.spines['left'].set_visible(False)
ax.grid(axis='x',color='.90',lw=.55);ax.set_axisbelow(True)
ax.axhline(.5,color='.83',lw=.65)
ax.plot([1.018,1.018],[0,1],transform=ax.transAxes,color='.85',lw=.6,clip_on=False)
ax.text(-.13,1.012,'Improvement',transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontsize=10,fontweight='bold')
ax.text(.076,1.012,'Deterioration',transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontsize=10,fontweight='bold')
ax.text(1.04,1.012,'Change',transform=ax.transAxes,ha='left',va='bottom',fontsize=9.5)
def signed(x):
 return f'−{abs(x):.4f}' if x<0 else f'+{x:.4f}' if x>0 else '0.0000'
for j,(a,row) in enumerate(s.iterrows()):
 v=row.brier_change_deployment_minus_raw
 elig=row.n_eligible>0
 if a=='ALL':
  ax.errorbar(v,j,xerr=[[v-ci.lower95],[ci.upper95-v]],color='black',fmt='D',ms=5.6,elinewidth=1.2,capsize=3,capthick=1.0,zorder=5)
 elif elig:
  ax.plot([0,v],[j,j],color='.47',lw=1.35,zorder=3)
  ax.plot(v,j,'o',color='black',ms=4.7,zorder=4)
 else:
  assert np.isclose(v,0,atol=1e-14)
  ax.plot(v,j,'o',mfc='white',mec='black',ms=4.8,zorder=4)
 ax.text(1.04,j,signed(v) if elig else 'Not adjusted',transform=ax.get_yaxis_transform(),ha='left',va='center',fontweight='bold' if a=='ALL' else 'normal',fontsize=9.5,clip_on=False)
ax.set_xlabel('Brier score difference (frozen policy − original BMC-N)',labelpad=7)
# B: expected counts from the sum of probabilities and actual exceedances.
ax2.set_title('B  Expected and observed threshold exceedances',loc='left',fontweight='bold',pad=11)
vals=np.array([pooled.n_tested*pooled.raw_mean_predicted,pooled.n_tested*pooled.deployment_mean_predicted,pooled.n_exceeds_r],float)
assert np.allclose(vals,[466*overall.raw_mean_predicted,466*overall.deployment_mean_predicted,overall.n_exceeds_r],atol=1e-10)
xx=np.arange(3)
ax2.bar(xx,vals,width=.52,color=['.27','.68','white'],edgecolor='black',linewidth=.8,zorder=3)
ax2.axhline(vals[2],color='black',linestyle=':',linewidth=1.1,zorder=4)
for q,v in zip(xx,vals):
 label=(f'{v:.1f}' if q<2 else f'{v:.0f}')+f' ({v/pooled.n_tested*100:.1f}%)'
 ax2.text(q,v+5,label,ha='center',va='bottom',fontweight='bold',fontsize=10)
ax2.set_ylim(0,185);ax2.set_yticks([0,40,80,120,160]);ax2.set_xlim(-.65,2.65)
ax2.set_xticks(xx,['Original BMC-N\n(expected)','Frozen recalibration\npolicy (expected)','Observed\n(actual)'])
ax2.tick_params(axis='x',length=0,pad=5);ax2.set_ylabel('Threshold exceedances (count)')
ax2.grid(axis='y',color='.90',linewidth=.55);ax2.set_axisbelow(True)
print('Expected and observed counts:',vals)
f=out/'Figure_3_Threshold_Probability_Counts_Grayscale.png'
fig.savefig(f,dpi=600,bbox_inches='tight',pad_inches=.12)
fig.savefig(w/'Figure_3_Threshold_Probability_Counts_Grayscale.pdf',bbox_inches='tight',pad_inches=.12)
plt.close(fig)
im=Image.open(f).convert('RGB');arr=np.asarray(im)
assert np.array_equal(arr[:,:,0],arr[:,:,1]) and np.array_equal(arr[:,:,1],arr[:,:,2])
print(f.name,im.size, 'Aggregate values and pooled confidence interval verified.')
im.thumbnail((1150,1150));im.save(w/'Figure_3_Threshold_Probability_Counts_Grayscale_preview.png')
