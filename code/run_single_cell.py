"""Rebuild donor-based compartment and fibroblast state analyses from public study count extracts."""
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'S1_Data'
PANELS=pd.read_csv(DATA/'panel_membership.csv').groupby('panel',sort=False).gene.agg(list).to_dict()
CONTRASTS=[('fibroblast','epithelial'),('endothelial','epithelial'),('endothelial','fibroblast')]

def save(name,table):
    table.to_csv(out/(name+'.csv'),index=False)

def effect(v):
    v=np.asarray(v,float);assert np.isfinite(v).all();n=len(v);nz=v[v!=0]
    if n:
        rng=np.random.default_rng(20261010);ci=np.quantile(v[rng.integers(n,size=(10000,n))].mean(1),[.025,.975]);loo=(v.sum()-v)/(n-1) if n>1 else [np.nan]
    else:ci=[np.nan]*2;loo=[np.nan]
    return dict(n=n,positive=int((v>0).sum()),negative=int((v<0).sum()),zero=int((v==0).sum()),mean=float(np.mean(v)) if n else np.nan,ci_low=ci[0],ci_high=ci[1],sign_p=stats.binomtest(int((nz>0).sum()),len(nz)).pvalue if len(nz) else 1,loo_min=float(np.min(loo)),loo_max=float(np.max(loo)))
def contrasts(t,cohort,method):
    result=[];values=[]
    for c1,c2 in CONTRASTS:
        x=t[t.n>=20].pivot(index='donor',columns='compartment',values='value').reindex(columns=[c1,c2]).dropna();d=x[c1]-x[c2]
        result.append(dict(cohort=cohort,method=method,comparison=c1+'-'+c2,**effect(d)))
        values.extend(dict(cohort=cohort,method=method,comparison=c1+'-'+c2,donor=i,difference=v) for i,v in d.items())
    for r,q in zip(result,stats.false_discovery_control([r['sign_p'] for r in result])):r['q_BH_3']=q
    return result,values
def compartment(a,label):
    a=a[a.compartment.isin(['fibroblast','endothelial','epithelial'])].copy();assert (a.depth>0).all()
    a['detected']=(a.ACKR3>0).astype(float);a['CP10K']=a.ACKR3/a.depth*1e4
    rows=[];vals=[];tables=[]
    def summarize(d,col,method):
        t=d.groupby(['donor','compartment']).agg(n=('cell','size'),value=(col,'mean'),median_depth=('depth','median'),sum_UMI=('depth','sum'),sum_ACKR3=('ACKR3','sum')).reset_index();t['method']=method;t['cohort']=label
        if method=='aggregate_CP10K':t['value']=t.sum_ACKR3/t.sum_UMI*1e4
        r,v=contrasts(t,label,method);rows.extend(r);vals.extend(v);tables.append(t)
    summarize(a,'detected','observed_all');summarize(a,'CP10K','mean_cell_CP10K');summarize(a,'CP10K','aggregate_CP10K')
    for m in [1000,2000,5000]:
        d=a[a.depth>=m].copy();d['expected_detect']=stats.hypergeom.sf(0,d.depth.to_numpy(dtype=np.int64),d.ACKR3.to_numpy(dtype=np.int64),m)
        assert d.expected_detect.between(-1e-12,1+1e-12).all() and (d.expected_detect<=d.detected+1e-12).all()
        summarize(d,'detected',f'observed_Dge{m}');summarize(d,'expected_detect',f'rarefied_{m}')
    return rows,vals,tables
def states(a,label):
    a=a[a.compartment=='fibroblast'].copy();a['positive']=a.ACKR3>0
    assert a[list(set(sum(PANELS.values(),[])))].notna().all().all()
    for name,genes in PANELS.items():
        cp=a[genes].div(a.depth,axis=0)*1e4;a[name+'_CP10K']=cp.mean(axis=1);a[name+'_logCP10K']=np.log1p(cp).mean(axis=1)
    values=[];elig=[];balance=[];reg=[]
    for donor,g in a.groupby('donor',sort=True):
        pos=g[g.positive];neg=g[~g.positive];ok=len(g)>=20 and len(pos)>=3 and len(neg)>=3
        elig.append(dict(cohort=label,donor=donor,n=len(g),n_positive=len(pos),n_negative=len(neg),eligible=ok))
        if not ok:continue
        for name in PANELS:
            for scale in ['CP10K','logCP10K']:values.append(dict(cohort=label,donor=donor,module=name,method=scale,difference=pos[name+'_'+scale].mean()-neg[name+'_'+scale].mean()))
        pairs=[]
        for _,s in g.groupby('subtype',sort=True):
            p=s[s.positive].sort_values('cell');n=s[~s.positive].sort_values('cell');unused=set(n.index)
            for i,r in p.iterrows():
                cand=n.loc[n.index.isin(unused)]
                if cand.empty:break
                dist=np.abs(np.log10(cand.depth)-np.log10(r.depth));j=dist.idxmin()
                if dist.loc[j]<=.1:pairs.append((i,j));unused.remove(j)
        d0=np.log10(pos.depth).mean()-np.log10(neg.depth).mean()
        pi,ni=zip(*pairs) if pairs else ([],[]);gp=g.loc[list(pi)];gn=g.loc[list(ni)]
        d1=np.log10(gp.depth).mean()-np.log10(gn.depth).mean() if pairs else np.nan
        balance.append(dict(cohort=label,donor=donor,n_positive=len(pos),pairs=len(pairs),positive_retained_fraction=len(pairs)/len(pos),mean_log10depth_difference_before=d0,mean_log10depth_difference_after=d1,max_pair_log10depth_difference=float(np.max(np.abs(np.log10(gp.depth.to_numpy())-np.log10(gn.depth.to_numpy())))) if pairs else np.nan))
        if len(pairs)>=3:
            for name in PANELS:values.append(dict(cohort=label,donor=donor,module=name,method='depth_matched_CP10K',difference=gp[name+'_CP10K'].mean()-gn[name+'_CP10K'].mean()))
        for add_pan in [False,True]:
            x=np.column_stack([np.ones(len(g)),g.positive.astype(float),np.log1p(g.depth),pd.get_dummies(g.subtype,drop_first=True).to_numpy(float)]+([g.panFib_CP10K] if add_pan else []));y=g.iCAF_CP10K.to_numpy()
            rank=np.linalg.matrix_rank(x);rank0=np.linalg.matrix_rank(np.delete(x,1,axis=1));okreg=rank>rank0 and len(g)-rank>=5
            coef=float(np.linalg.lstsq(x,y,rcond=None)[0][1]) if okreg else np.nan
            reg.append(dict(cohort=label,donor=donor,method='joint_depth_subtype'+('_panFib' if add_pan else ''),n=len(g),rank=int(rank),columns=x.shape[1],exposure_estimable=okreg,coefficient=coef))
    v=pd.DataFrame(values);summary=[]
    if len(v):
        for (method,mod),g in v.groupby(['method','module']):summary.append(dict(cohort=label,method=method,module=mod,**effect(g.difference)))
        t=pd.DataFrame(summary);t['q_BH_3']=t.groupby('method').sign_p.transform(lambda x:stats.false_discovery_control(x));save(label+'_state_tests',t);summary=t.to_dict('records')
    save(label+'_state_values',v);save(label+'_state_eligibility',pd.DataFrame(elig));save(label+'_matching_balance',pd.DataFrame(balance));save(label+'_joint_regression_donors',pd.DataFrame(reg))
    for method in sorted(set(r['method'] for r in reg)):
        z=[r['coefficient'] for r in reg if r['method']==method and r['exposure_estimable']];summary.append(dict(cohort=label,method=method,module='iCAF',**effect(z),q_BH_3=np.nan))
    return summary

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',required=True,type=Path)
    out=parser.parse_args().out
    out.mkdir(parents=True,exist_ok=True)
    tests,values,summaries,state=[],[],[],[]
    for path in sorted((DATA/'cells').glob('*.csv.gz')):
        cohort=path.name.split('.')[0]
        d=pd.read_csv(path)
        print(cohort,len(d),'cells',flush=True)
        t,v,s=compartment(d,cohort)
        tests.extend(t);values.extend(v);summaries.extend(s);state.extend(states(d,cohort))
    assert len(tests)==108
    save('compartment_tests',pd.DataFrame(tests))
    save('compartment_patient_differences',pd.DataFrame(values))
    save('compartment_patient_summary',pd.concat(summaries))
    save('state_tests_all',pd.DataFrame(state))

