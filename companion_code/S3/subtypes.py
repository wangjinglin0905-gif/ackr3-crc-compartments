"""Descriptive endothelial sensitivity using source subtypes shared by the paired tissues."""
from pathlib import Path
import numpy as np
import pandas as pd
from analyze import COHORTS, expected_detection

def run(root):
    dest=root/'tables'
    main=pd.read_csv(dest/'pair_eligibility.csv')
    keys=['patient','chemistry']
    out=[]
    detail=[]
    for co in COHORTS:
        selected=main[(main.cohort==co)&(main.threshold==2000)&(main.lineage=='endothelial')&main.eligible]
        cells=pd.read_csv(root/(co+'_cells.csv.gz'))
        d=cells[(cells.lineage=='endothelial')&(cells.depth>=2000)].merge(selected[keys],on=keys,validate='many_to_one')
        d['pct']=100*expected_detection(d.depth,d.ACKR3,2000)
        counts=d.groupby(keys+['subtype','tissue']).pct.agg(['size','mean']).unstack()
        counts.columns=['_'.join(x) for x in counts.columns]
        counts=counts.reset_index()
        for _,row in selected.iterrows():
            sub=counts[(counts.patient==row.patient)&(counts.chemistry==row.chemistry)].copy()
            ok=sub[sub.size_Tumor.ge(5)&sub.size_Normal.ge(5)].copy()
            ok['shared_weight']=ok[['size_Tumor','size_Normal']].min(axis=1)
            if len(ok):
                ok['shared_weight']/=ok.shared_weight.sum()
                ok['cohort']=co
                detail.extend(ok.to_dict('records'))
            out.append(dict(cohort=co,patient=row.patient,chemistry=row.chemistry,n_shared=len(ok),tumor_coverage=ok.size_Tumor.sum()/row.cells_Tumor,normal_coverage=ok.size_Normal.sum()/row.cells_Normal,unadjusted=row.detection_pct_Tumor-row.detection_pct_Normal,standardized=(float(np.dot(ok.shared_weight,ok.mean_Tumor-ok.mean_Normal)) if len(ok) else np.nan)))
    strata=pd.DataFrame(out)
    strata.to_csv(dest/'endothelial_subtype_coverage.csv',index=False)
    pd.DataFrame(detail).to_csv(dest/'endothelial_subtype_weights.csv',index=False)
    pairs=strata.dropna(subset=['standardized']).groupby(['cohort','patient'])[['unadjusted','standardized']].mean().reset_index()
    pairs.to_csv(dest/'endothelial_subtype_patient_effects.csv',index=False)
    print(pairs.groupby('cohort')[['unadjusted','standardized']].agg(['count','mean']))
if __name__=='__main__':
    run(Path(__file__).resolve().parent)
