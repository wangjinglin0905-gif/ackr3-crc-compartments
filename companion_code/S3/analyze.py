"""Reproduce the analysis from the included lineage-specific cell extracts."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest, false_discovery_control

COHORTS = ['GSE132465','GSE178341']
LINEAGES = ['endothelial','fibroblast']
def expected_detection(depth, target, m):
    d = np.asarray(depth,dtype=np.int64)
    k = np.asarray(target,dtype=np.int64)
    assert (d>=m).all() and (k<=d).all()
    certain=d-k<m
    logzero=np.zeros(len(d))
    for i in range(int(k.max(initial=0))):
        apply=(k>i)&~certain
        logzero[apply]+=np.log1p(-m/(d[apply]-i))
    return np.where(certain,1.,-np.expm1(logzero))

def analyze(src,dest):
    dest.mkdir(parents=True,exist_ok=True)
    groups=[]
    for cohort in COHORTS:
        data=pd.read_csv(src/(cohort+'_cells.csv.gz'))
        for threshold in [0,1000,2000,5000]:
            sub=data.loc[data.depth>=threshold].copy()
            if threshold:
                sub['prob']=expected_detection(sub.depth,sub.ACKR3,threshold)
            else:
                sub['prob']=(sub.ACKR3>0).astype(float)
            stats=(sub.groupby(['lineage','patient','chemistry','tissue']).agg(cells=('cell','size'),depth=('depth','sum'),target=('ACKR3','sum'),detected=('ACKR3',lambda s:s.gt(0).sum()), detection_pct=('prob',lambda s:100*s.mean())).reset_index())
            stats['cp10k']=10000*stats.target/stats.depth
            stats['threshold']=threshold
            stats['cohort']=cohort
            groups.append(stats)
    counts=pd.concat(groups,ignore_index=True)
    counts.to_csv(dest/'counts_by_tissue.csv',index=False)
    both=counts.pivot(index=['cohort','threshold','lineage','patient','chemistry'],columns='tissue',values=['cells','cp10k','detection_pct']).reset_index()
    both.columns=['_'.join(filter(None,col)) for col in both.columns]
    both['eligible']=both.cells_Normal.ge(20)&both.cells_Tumor.ge(20)
    both.to_csv(dest/'pair_eligibility.csv',index=False)
    metrics=['detection_pct','cp10k']
    ok=both.loc[both.eligible].copy()
    patient=ok.groupby(['cohort','threshold','lineage','patient'])[[m+'_'+t for m in metrics for t in ('Normal','Tumor')]].mean().reset_index()
    for metric in metrics:
        patient[metric+'_difference']=patient[metric+'_Tumor']-patient[metric+'_Normal']
    patient.to_csv(dest/'patient_effects.csv',index=False)
    results=[]
    for co in COHORTS:
        for lin in LINEAGES:
            for threshold in [0,1000,2000,5000]:
                g=patient.loc[(patient.cohort==co)&(patient.lineage==lin)&(patient.threshold==threshold)]
                for metric in metrics:
                    v=g[metric+'_difference'].to_numpy()
                    n=len(v)
                    pos=int((v>0).sum())
                    neg=int((v<0).sum())
                    ci=np.quantile(np.random.default_rng(20261129).choice(v,(20000,n)).mean(axis=1),[.025,.975]) if n>=3 else [np.nan,np.nan]
                    loo=(v.sum()-v)/(n-1) if n>1 else np.array([np.nan])
                    primary_grid=(threshold==2000 and metric=='detection_pct')
                    p=(binomtest(pos,pos+neg).pvalue if pos+neg else 1.) if primary_grid and n>=3 else np.nan
                    results.append(dict(cohort=co,lineage=lin,threshold=threshold,metric=metric,n=n,positive=pos,negative=neg,zero=n-pos-neg,normal=g[metric+'_Normal'].mean(),tumor=g[metric+'_Tumor'].mean(),mean_difference=v.mean() if n else np.nan,ci025=ci[0],ci975=ci[1],loo_min=loo.min(),loo_max=loo.max(),sign_p=p))
    summary=pd.DataFrame(results)
    valid=summary.sign_p.notna()
    p=summary.loc[valid,'sign_p'].to_numpy()
    if len(p):
        summary.loc[valid,'q_four']=false_discovery_control(np.r_[p,np.ones(4-len(p))])[:len(p)]
    summary.to_csv(dest/'summary.csv',index=False)
    print(summary[summary.threshold.eq(2000)&summary.metric.eq('detection_pct')].to_string(index=False))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--input',type=Path,default=Path(__file__).resolve().parent)
    ap.add_argument('--output',type=Path,default=Path(__file__).resolve().parent/'tables')
    a=ap.parse_args()
    analyze(a.input,a.output)
