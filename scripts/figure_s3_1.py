import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, PercentFormatter
from pathlib import Path
import argparse
parser=argparse.ArgumentParser(description="Reproduce approved figure from public aggregate summaries.")
parser.add_argument("--input-dir",type=Path,required=True)
parser.add_argument("--output-dir",type=Path,required=True)
args=parser.parse_args()
args.output_dir.mkdir(parents=True,exist_ok=True)
root=args.input_dir
b=pd.read_csv(root/'pooled_reliability_bins.csv')
summ=pd.read_csv(root/'probability_performance.csv').query("scope=='overall'").iloc[0]
for method,label in [('Original','raw_ece_10'),('Frozen policy','deployment_ece_10')]:
    z=b.loc[b.method==method]
    assert len(z)==10 and z.n.sum()==466 and z.n_exceeds.sum()==94
    assert (z.shown==z.n.ge(10)).all()
    ece=(z.n*(z.mean_predicted-z.observed_frequency).abs()).sum()/z.n.sum()
    assert np.isclose(ece,summ[label],atol=1e-12,rtol=0)
    print(method,'ECE',ece,'shown',z.loc[z.shown,'n'].sum())
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':.8,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'savefig.facecolor':'white'})
fig,axes=plt.subplots(1,2,figsize=(7.8,4.15),sharex=True,sharey=True)
for k,(ax,method,title) in enumerate(zip(axes,['Original','Frozen policy'],['A  Original BMC-N','B  Frozen recalibration policy'])):
    z=b[(b.method==method)&b.shown]
    ax.plot([0,1],[0,1],color='0.55',linestyle=(0,(3,3)),linewidth=1.15,zorder=1)
    ax.scatter(z.mean_predicted,z.observed_frequency,s=31,c='0.13',edgecolor='white',linewidth=.5,zorder=3)
    for row in z.itertuples():
        # Annotate bin counts; move labels near high-right bounds to the left.
        offs=(0,7)
        if row.mean_predicted>0.93:offs=(-8,6)
        ax.annotate(str(row.n),(row.mean_predicted,row.observed_frequency),xytext=offs,textcoords='offset points',ha='center',va='bottom',fontsize=8,color='0.22',zorder=4,bbox={'facecolor':'white','edgecolor':'none','pad':0.5})
    ax.set_xlim(-.035,1.035);ax.set_ylim(-.035,1.035);ax.set_aspect('equal',adjustable='box')
    ax.xaxis.set_major_locator(MultipleLocator(.2));ax.yaxis.set_major_locator(MultipleLocator(.2))
    ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    ax.grid(True,color='0.90',linewidth=.55);ax.set_axisbelow(True)
    ax.set_title(title,loc='left',fontsize=10.5,fontweight='bold',pad=12)
    value=summ['raw_ece_10' if k==0 else 'deployment_ece_10']*100
    ax.text(.07,.94,f'ECE = {value:.2f}%',transform=ax.transAxes,va='top',fontsize=9,fontweight='medium',bbox={'facecolor':'white','edgecolor':'none','pad':1.5})
axes[0].set_ylabel('Observed threshold-exceedance frequency')
fig.supxlabel('Mean predicted threshold-exceedance probability',fontsize=10,y=.042)
fig.subplots_adjust(left=.105,right=.985,bottom=.145,top=.875,wspace=.18)
out=args.output_dir/'Figure_S3.1_Threshold_Probability_Reliability_Grayscale.png'
fig.savefig(out,dpi=600,bbox_inches='tight',pad_inches=.12)
fig.savefig(args.output_dir/'reliability_preview.png',dpi=140,bbox_inches='tight',pad_inches=.12)
print(out)
