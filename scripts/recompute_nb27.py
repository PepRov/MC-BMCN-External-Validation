"""Recompute manuscript statistics from an authorised local NB27 matched evaluation.

Run on the private original file, not on public repository data. Outputs contain
aggregates only, but may include small strata; keep them outside public version control.
The formulas and fixed bootstrap seed are from NB27, with no new fitting.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("matched_csv",type=Path)
parser.add_argument("--output-dir",type=Path,required=True)
args=parser.parse_args()
args.output_dir.mkdir(parents=True,exist_ok=True)
EPS=1e-12
required=["oxford_guuid","antibiotic","observed_log2_mic","model_c_log2_mic",
          "bmc_n_median_log2_mic","bmc_n_lower95_log2_mic","bmc_n_upper95_log2_mic",
          "r_cutoff_mg_l_exclusive","deployment_recalibration_eligible",
          "bmc_n_raw_probability","bmc_n_deployment_probability"]
match=pd.read_csv(args.matched_csv,usecols=required)
def check(name,condition):
    if not bool(condition):raise ValueError("QC failed: "+name)
check("frozen matched cohort",len(match)==466 and match.oxford_guuid.nunique()==267 and match.antibiotic.nunique()==9 and not match.duplicated(["oxford_guuid","antibiotic"]).any())
check("complete fields",not match.isna().any().any())
check("valid probabilities",all(match[c].between(0,1).all() for c in ["bmc_n_raw_probability","bmc_n_deployment_probability"]))
check("clinical threshold positive",match.r_cutoff_mg_l_exclusive.gt(0).all())
y=match.observed_log2_mic
match["mc_error_log2"]=match.model_c_log2_mic-y
match["bmc_n_median_error_log2"]=match.bmc_n_median_log2_mic-y
match["within95"]=y.ge(match.bmc_n_lower95_log2_mic)&y.le(match.bmc_n_upper95_log2_mic)
match["below95"]=y.lt(match.bmc_n_lower95_log2_mic)
match["above95"]=y.gt(match.bmc_n_upper95_log2_mic)
match["interval_width_log2"]=match.bmc_n_upper95_log2_mic-match.bmc_n_lower95_log2_mic
match["observed_exceeds_r"]=y.gt(np.log2(match.r_cutoff_mg_l_exclusive))
check("frozen outcome counts",match.within95.sum()==418 and match.observed_exceeds_r.sum()==94)
def wilson(npos,n):
    if n==0:return np.nan,np.nan
    z=1.95996398454;p=npos/n;d=1+z*z/n
    m=(p+z*z/(2*n))/d;s=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0,m-s),min(1,m+s)
def point_metrics(e):
    e=np.asarray(e,float);mse=np.mean(e*e)
    return dict(mse=mse,rmse=np.sqrt(mse),mae=np.mean(np.abs(e)),bias=np.mean(e),within_one_fraction=np.mean(np.abs(e)<=1))
point_rows=[];coverage_rows=[]
for scope,a,t in [('overall','ALL',match)]+[('antibiotic',a,t) for a,t in match.groupby('antibiotic',sort=True)]:
    for method,col in [('MC','mc_error_log2'),('BMC-N median','bmc_n_median_error_log2')]:
        point_rows.append(dict(scope=scope,antibiotic=a,method=method,n=len(t),isolates=t.oxford_guuid.nunique(),**point_metrics(t[col])))
    for group,d in [('all',t),('exceeds_threshold',t.loc[t.observed_exceeds_r]),('does_not_exceed_threshold',t.loc[~t.observed_exceeds_r])]:
        n=len(d);inside=int(d.within95.sum())
        # Wilson intervals only for single-antibiotic summaries (one observation per isolate);
        # pooled estimates receive an isolate-cluster bootstrap in Cell 27.4.
        lo,hi=wilson(inside,n) if scope=='antibiotic' else (np.nan,np.nan)
        coverage_rows.append(dict(scope=scope,antibiotic=a,threshold_group=group,n=n,isolates=d.oxford_guuid.nunique(),n_within95=inside,n_below95=int(d.below95.sum()),n_above95=int(d.above95.sum()),
            coverage95=d.within95.mean(),coverage_wilson_lower95=lo,coverage_wilson_upper95=hi,mean_width_log2=d.interval_width_log2.mean()))
points=pd.DataFrame(point_rows);coverage=pd.DataFrame(coverage_rows)
def metrics(y,p):
    y=np.asarray(y,int);p=np.asarray(p,float);q=np.clip(p,EPS,1-EPS)
    idx=np.minimum(np.floor(np.clip(p,0,1)*10).astype(int),9)
    ece=sum((idx==i).mean()*abs(p[idx==i].mean()-y[idx==i].mean()) for i in range(10) if np.any(idx==i))
    high=p>=.90;low=p<=.10
    return dict(brier=np.mean((p-y)**2),log_loss=-np.mean(y*np.log(q)+(1-y)*np.log1p(-q)),ece_10=ece,
        mean_predicted=p.mean(),observed_rate=y.mean(),prediction_minus_observed=p.mean()-y.mean(),
        n_prob_ge_90=int(high.sum()),exceedance_fraction_in_ge_90=y[high].mean() if high.any() else np.nan,
        n_prob_le_10=int(low.sum()),nonexceedance_fraction_in_le_10=(1-y[low]).mean() if low.any() else np.nan)
def evaluate(t,scope,a):
    y=t.observed_exceeds_r.to_numpy(int)
    out=dict(scope=scope,antibiotic=a,n_tested=len(t),n_isolates=t.oxford_guuid.nunique(),n_exceeds_r=int(y.sum()),n_not_exceeds_r=int((1-y).sum()),n_eligible=int(t.deployment_recalibration_eligible.sum()))
    for label,col in [('raw','bmc_n_raw_probability'),('deployment','bmc_n_deployment_probability')]:
        out.update({f'{label}_{k}':v for k,v in metrics(y,t[col]).items()})
    out['brier_change_deployment_minus_raw']=out['deployment_brier']-out['raw_brier']
    out['log_loss_change_deployment_minus_raw']=out['deployment_log_loss']-out['raw_log_loss']
    return out
groups=[('overall','ALL',match)]+[('antibiotic',a,t) for a,t in match.groupby('antibiotic',sort=True)]
eligible_match=match.loc[match.deployment_recalibration_eligible]
if len(eligible_match):groups.append(('eligible_subset','ALL_ELIGIBLE',eligible_match))
prob_summary=pd.DataFrame([evaluate(t,scope,a) for scope,a,t in groups])
# For ineligible antibiotics deployment is the raw BMC-N prediction, not a distinct recalibration.
check('Ineligible threshold probabilities are unchanged',np.array_equal(match.loc[~match.deployment_recalibration_eligible,'bmc_n_raw_probability'],match.loc[~match.deployment_recalibration_eligible,'bmc_n_deployment_probability']))
rel_rows=[]
for scope,a,t in groups:
    for method,col in [('raw','bmc_n_raw_probability'),('deployment','bmc_n_deployment_probability')]:
        p=t[col].to_numpy(float);y=t.observed_exceeds_r.to_numpy(int);idx=np.minimum(np.floor(np.clip(p,0,1)*10).astype(int),9)
        for i in range(10):
            sel=idx==i;n=int(sel.sum());e=int(y[sel].sum())
            lo,hi=wilson(e,n) if scope=='antibiotic' else (np.nan,np.nan)
            rel_rows.append(dict(scope=scope,antibiotic=a,method=method,bin_low=i/10,bin_high=(i+1)/10,n=n,n_exceeds_r=e,
                mean_predicted=p[sel].mean() if n else np.nan,observed_fraction=y[sel].mean() if n else np.nan,
                wilson_lower95=lo,wilson_upper95=hi))
reliability=pd.DataFrame(rel_rows)
for scope,a,t in groups:
    d=reliability.loc[(reliability.scope==scope)&(reliability.antibiotic==a)]
    check(f'{scope}/{a}: reliability counts complete',d.groupby('method').n.sum().eq(len(t)).all())
# Paired descriptive cluster bootstrap for pooled estimates: sample whole Oxford isolates.
# Preserve all measured MIC observations within each sampled isolate.
rng=np.random.default_rng(2701);B=5000
d=match.assign(mc_sq=match.mc_error_log2**2,bmc_median_sq=match.bmc_n_median_error_log2**2,
               raw_sq=(match.bmc_n_raw_probability-match.observed_exceeds_r.astype(float))**2,
               deployment_sq=(match.bmc_n_deployment_probability-match.observed_exceeds_r.astype(float))**2)
d['delta_brier']=d.deployment_sq-d.raw_sq
boot_rows=[]
for label,t in [('all_466',d),('deployment_eligible_only',d.loc[d.deployment_recalibration_eligible])]:
    if t.empty:continue
    sums=t.groupby('oxford_guuid')[['within95','mc_sq','bmc_median_sq','raw_sq','deployment_sq','delta_brier']].sum()
    n=t.groupby('oxford_guuid').size().reindex(sums.index).to_numpy(float)
    v=sums.to_numpy(float);k=len(n)
    draws=rng.integers(0,k,size=(B,k))
    denom=n[draws].sum(axis=1)
    for j,name in enumerate(sums.columns):
        stats=v[draws,j].sum(axis=1)/denom
        boot_rows.append(dict(subset=label,metric=name,n_observations=len(t),n_isolates=k,estimate=v[:,j].sum()/n.sum(),lower95=np.quantile(stats,.025),upper95=np.quantile(stats,.975),bootstrap_replicates=B))
bootstrap=pd.DataFrame(boot_rows)

for name,table in {
    "OS_NB27_Point_Prediction_Summary.csv":points,
    "OS_NB27_Predictive_Interval_Coverage.csv":coverage,
    "OS_NB27_Threshold_Probability_Summary.csv":prob_summary,
    "OS_NB27_Reliability_Bins.csv":reliability,
    "OS_NB27_Isolate_Cluster_Bootstrap.csv":bootstrap
}.items():
    table.to_csv(args.output_dir/name,index=False)
print("Completed aggregate-only NB27 recomputation. Keep local outputs private until reviewed.")
