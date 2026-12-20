from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, MultipleLocator
from PIL import Image

import argparse
parser=argparse.ArgumentParser(description="Reproduce approved figure from authorised local inputs.")
parser.add_argument("--input-dir",type=Path,required=True)
parser.add_argument("--output-dir",type=Path,required=True)
args=parser.parse_args()
args.output_dir.mkdir(parents=True,exist_ok=True)
inp=args.input_dir
out=args.output_dir
preview=out
d=pd.read_csv(inp/'OS_NB27_Oxford_Matched_Evaluation.csv')
source_coverage=pd.read_csv(inp/'OS_NB27_Predictive_Interval_Coverage.csv')
source_probability=pd.read_csv(inp/'OS_NB27_Threshold_Probability_Summary.csv')
source_point=pd.read_csv(inp/'OS_NB24_Comparison_Summary.csv')
source_boot=pd.read_csv(inp/'OS_NB27_Isolate_Cluster_Bootstrap.csv')
assert len(d)==466 and d.oxford_guuid.nunique()==267 and d.antibiotic.nunique()==9 and not d.duplicated(['oxford_guuid','antibiotic']).any()
x=d.model_c_log2_mic.to_numpy(float); y=d.observed_log2_mic.to_numpy(float)
lo=d.bmc_n_lower95_log2_mic.to_numpy(float); med=d.bmc_n_median_log2_mic.to_numpy(float); hi=d.bmc_n_upper95_log2_mic.to_numpy(float)
raw=d.bmc_n_raw_probability.to_numpy(float); depl=d.bmc_n_deployment_probability.to_numpy(float)
obs=y>np.log2(d.r_cutoff_mg_l_exclusive.to_numpy(float))
inside=(y>=lo)&(y<=hi)
assert np.array_equal(inside,d.within95.to_numpy()) and np.array_equal(obs,d.observed_exceeds_r.to_numpy()) and inside.sum()==418 and obs.sum()==94
assert np.allclose(x,d.oxford_model_c_log2_mic) and np.allclose(x-y,d.mc_error_log2)
assert np.allclose(med-y,d.bmc_n_median_error_log2)
assert np.array_equal(raw[~d.deployment_recalibration_eligible],depl[~d.deployment_recalibration_eligible])
assert np.isfinite(np.column_stack([x,y,lo,med,hi,raw,depl])).all() and np.all((raw>=0)&(raw<=1)&(depl>=0)&(depl<=1))
assert np.all(lo<=med) and np.all(med<=hi)
ab=sorted(d.antibiotic.unique())
scopes=[('overall','ALL',d)]+[('antibiotic',a,d.loc[d.antibiotic.eq(a)]) for a in ab]+[('eligible_subset','ALL_ELIGIBLE',d.loc[d.deployment_recalibration_eligible])]
def prob_stats(t,column):
    p=t[column].to_numpy(float); o=t.observed_exceeds_r.to_numpy(int)
    b=np.minimum(np.floor(p*10).astype(int),9)
    q=np.clip(p,1e-12,1-1e-12)
    ece=sum(np.mean(b==j)*abs(p[b==j].mean()-o[b==j].mean()) for j in range(10) if np.any(b==j))
    return dict(brier=np.mean((p-o)**2),log_loss=-np.mean(o*np.log(q)+(1-o)*np.log1p(-q)),ece_10=ece,mean_predicted=p.mean(),observed_rate=o.mean())
for scope,a,t in scopes:
    q=source_probability.loc[source_probability.scope.eq(scope)&source_probability.antibiotic.eq(a)].iloc[0]
    assert q.n_tested==len(t) and q.n_exceeds_r==t.observed_exceeds_r.sum()
    for kind,col in [('raw','bmc_n_raw_probability'),('deployment','bmc_n_deployment_probability')]:
        for field,val in prob_stats(t,col).items():
            assert np.isclose(val,q[f'{kind}_{field}'],rtol=0,atol=1e-10),(a,kind,field,val,q[f'{kind}_{field}'])
    if scope=='eligible_subset': continue
    q2=source_point.loc[source_point.scope.eq(scope)&source_point.antibiotic.eq(a)&source_point.method.eq('MC')].iloc[0]
    err=t.mc_error_log2.to_numpy()
    for field,val in [('mse',np.mean(err**2)),('rmse',np.sqrt(np.mean(err**2))),('mae',np.mean(abs(err))),('bias',np.mean(err)),('within_one_fraction',np.mean(abs(err)<=1))]:
        assert np.isclose(q2[field],val,rtol=0,atol=1e-10)
    for group,tt in [('all',t),('exceeds_threshold',t[t.observed_exceeds_r]),('does_not_exceed_threshold',t[~t.observed_exceeds_r])]:
        z=source_coverage.loc[source_coverage.scope.eq(scope)&source_coverage.antibiotic.eq(a)&source_coverage.threshold_group.eq(group)].iloc[0]
        assert z.n==len(tt) and z.n_within95==tt.within95.sum()
        assert z.n_below95==tt.below95.sum() and z.n_above95==tt.above95.sum()
        if len(tt):
            assert np.isclose(z.mean_width_log2,tt.interval_width_log2.mean(),rtol=0,atol=1e-10)

plt.rcParams.update({
    'font.family':'Liberation Serif','font.size':10,'axes.labelsize':10,
    'axes.titlesize':10,'axes.linewidth':0.65,'xtick.labelsize':9,'ytick.labelsize':9,
    'xtick.major.width':0.65,'ytick.major.width':0.65,
    'legend.fontsize':9,'mathtext.fontset':'stix','figure.facecolor':'white',
    'axes.facecolor':'white','savefig.facecolor':'white','pdf.fonttype':42,
    'axes.spines.top':False,'axes.spines.right':False,
})
names={'ALL':'Overall','amoxicillin-clavulanic acid':'Amoxicillin–clavulanic acid','piperacillin-tazobactam':'Piperacillin–tazobactam','trimethoprim-sulfamethoxazole':'Trimethoprim–sulfamethoxazole'}
def name(a):return names.get(a,a.capitalize())
def shortname(a):
    return name(a).replace('Amoxicillin–clavulanic acid','Amoxicillin–\nclavulanic acid').replace('Trimethoprim–sulfamethoxazole','Trimethoprim–\nsulfamethoxazole')
def save(fig,filename):
    dest=out/filename
    fig.savefig(dest,dpi=600,facecolor='white',bbox_inches='tight',pad_inches=.10)
    fig.savefig(preview/filename.replace('.png','.pdf'),facecolor='white',bbox_inches='tight',pad_inches=.10)
    plt.close(fig)
    im=Image.open(dest).convert('RGB')
    ar=np.asarray(im)
    assert np.array_equal(ar[:,:,0],ar[:,:,1]) and np.array_equal(ar[:,:,1],ar[:,:,2]), 'Not grayscale'
    print(dest.name,im.size,dest.stat().st_size,'bytes',flush=True)
    im.thumbnail((1100,1100))
    im.save(preview/filename.replace('.png','_preview.png'))

# Figure 1: original observation-level data, offsets verified constant per antibiotic.
fig,axs=plt.subplots(3,3,figsize=(7.65,8.5))
fig.subplots_adjust(left=.095,right=.985,top=.955,bottom=.13,wspace=.30,hspace=.57)
for i,(ax,a) in enumerate(zip(axs.ravel(),ab)):
    t=d.loc[d.antibiotic.eq(a)]
    x=t.model_c_log2_mic.to_numpy();y=t.observed_log2_mic.to_numpy()
    shifts=t[['bmc_n_lower95_log2_mic','bmc_n_median_log2_mic','bmc_n_upper95_log2_mic']].to_numpy()-x[:,None]
    assert np.allclose(shifts,shifts[0],rtol=0,atol=1e-10)
    e0,em,e1=shifts[0]
    vmin=min(x.min(),y.min(),t.bmc_n_lower95_log2_mic.min())
    vmax=max(x.max(),y.max(),t.bmc_n_upper95_log2_mic.max())
    pad=max(.22,.045*(vmax-vmin))
    mn,mx=vmin-pad,vmax+pad;g=np.array([mn,mx])
    ax.fill_between(g,g+e0,g+e1,color='0.87',linewidth=0,zorder=0)
    ax.plot(g,g+em,color='black',linewidth=1.05,zorder=2)
    ax.plot(g,g,color='0.32',linestyle=':',linewidth=1.20,zorder=3)
    ok=t.within95.to_numpy(); 
    ax.scatter(x[ok],y[ok],s=14,c='0.20',alpha=.62,edgecolors='none',zorder=4)
    ax.scatter(x[~ok],y[~ok],s=24,facecolors='white',edgecolors='black',linewidth=.85,marker='^',zorder=5)
    ax.set(xlim=(mn,mx),ylim=(mn,mx));ax.set_aspect('equal',adjustable='box')
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4,integer=True));ax.yaxis.set_major_locator(MaxNLocator(nbins=4,integer=True))
    ax.grid(color='0.90',linewidth=.35,zorder=-2)
    ax.set_title(f'{shortname(a)}\n$n$ = {len(t)}; coverage {ok.mean()*100:.1f}%',pad=5)
fig.supxlabel('MC-predicted log₂ MIC',y=.080,fontsize=11)
fig.supylabel('Observed log₂ MIC',x=.017,fontsize=11)
fig.legend(handles=[
    Line2D([0],[0],color='.32',ls=':',lw=1.2,label='MC identity'),
    Line2D([0],[0],color='black',lw=1.05,label='BMC-N median'),
    Patch(facecolor='0.87',edgecolor='none',label='95% predictive interval'),
    Line2D([],[],marker='o',ls='',color='.20',markersize=4,label='Within interval'),
    Line2D([],[],marker='^',ls='',markerfacecolor='white',markeredgecolor='black',markersize=5,label='Outside interval')
],loc='lower center',bbox_to_anchor=(.54,.006),ncol=3,frameon=False,columnspacing=1.1,handletextpad=.45)
save(fig,'Figure_1_External_MIC_and_BMCN_Intervals_Grayscale.png')

