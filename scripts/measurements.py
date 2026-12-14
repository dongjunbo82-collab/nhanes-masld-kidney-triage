"""Coordinate laboratory measures and describe missingness."""
from pathlib import Path
import importlib.util,json
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('prep',ROOT/'scripts/cohort.py')
prep=importlib.util.module_from_spec(spec);spec.loader.exec_module(prep)
out=ROOT/'outputs/sensitivity';out.mkdir(exist_ok=True)
d=pd.read_csv(ROOT/'data/processed/masld_kidney.csv')
parts=[]
for period,folder,name in [(d.period.unique()[0],'raw_2017_2020','P_ALB_CR'),(d.period.unique()[1],'raw','ALB_CR_L')]:
    u=pd.read_sas(ROOT/f'data/{folder}/{name}.xpt',format='xport')
    x=d[d.period==period].merge(u[['SEQN','URXUMA','URXUCR','URDUMALC']],on='SEQN',how='left',validate='one_to_one')
    parts.append(x)
d=pd.concat(parts,ignore_index=True)
late=d.period==d.period.unique()[1]
# Full precision is used; published URDACT rounding is not propagated.
d['urine_albumin_old_scale']=d.URXUMA
d.loc[late,'urine_albumin_old_scale']=-1.643+1.189*d.loc[late,'URXUMA']
d['urine_negative_prediction']=(d.urine_albumin_old_scale<0).astype(int)
# Values predicted below zero are retained at zero only for the binary >=30
# classification, never treated as quantitatively measured negative albumin.
d['uacr_old_scale']=100*d.urine_albumin_old_scale.clip(lower=0)/d.URXUCR
scenarios=[]
for scenario in ['Native','Urine coordinated','ALT coordinated','Joint coordinated']:
    for period in d.period.unique():
        x=d[d.period==period].copy()
        if period==d.period.unique()[1]:
            if scenario in ['Urine coordinated','Joint coordinated']:x['URDACT']=x.uacr_old_scale
            if scenario in ['ALT coordinated','Joint coordinated']:x['LBXSATSI']=-1.529+1.035*x.LBXSATSI
            if scenario=='Joint coordinated':x['LBXSTR']=-.8463+.9879*x.LBXSTR
        x=prep.derive_common(x,period,'WTMECPRP' if period==d.period.unique()[0] else 'WTPH2YR')
        x['scenario']=scenario;scenarios.append(x)
allx=pd.concat(scenarios,ignore_index=True)
allx.to_csv(out/'measurement_scenarios.csv',index=False)
native=allx[allx.scenario=='Native'].set_index('SEQN')
for col in ['fib4','safe','nfs','apri','egfr_2021','kidney_abnormal','base_masld']:
    assert np.allclose(native.loc[d.SEQN,col],d[col],equal_nan=True),col
trans=[]
for scenario in ['Urine coordinated','ALT coordinated','Joint coordinated']:
    x=allx[(allx.scenario==scenario)&(allx.period==d.period.unique()[1])].set_index('SEQN')
    a=d[(d.period==d.period.unique()[1])&(d.base_masld==1)].set_index('SEQN')
    for old in [0,1,'Unknown']:
        for new in [0,1,'Unknown']:
            v=a.kidney_abnormal.fillna('Unknown').eq(old)&x.loc[a.index,'kidney_abnormal'].fillna('Unknown').eq(new)
            trans.append(dict(scenario=scenario,old=old,new=new,n=int(v.sum()),weight=float(a.loc[v,'analysis_weight'].sum())))
pd.DataFrame(trans).to_csv(out/'classification_transitions.csv',index=False)
flow=[];chars=[]
for period,x in d.groupby('period',sort=False):
    universe=x.analysis_universe.eq(1)
    # Sequential non-overlapping exclusions, with CAP missing shown first.
    rem=universe.copy();stages=[('CAP missing',x.LUXCAPM.isna()),('Elastography incomplete or unreliable',x.vcte_reliable.ne(1)),('No CAP-defined steatosis',x.steatosis_248.ne(1)),('No observed metabolic criterion',x.cmrf_any.ne(1)),('Alcohol status unknown',x.masld_alcohol.isna()),('Alcohol above limit',x.masld_alcohol.eq(0)),('Viral status unknown',x.no_active_viral.isna()),('Active viral hepatitis',x.no_active_viral.eq(0)),('Kidney status unknown',x.kidney_abnormal.isna())]
    groups={}
    for label,mask in stages:
        keep=rem&mask;groups[label]=keep;flow.append(dict(period=period,stage=label,n=int(keep.sum())));rem&=~mask
    assert int(rem.sum())==int((x.base_masld.eq(1)&x.kidney_abnormal.notna()).sum())
    groups['Retained; kidney abnormality']=rem&x.kidney_abnormal.eq(1)
    groups['Retained; no kidney abnormality']=rem&x.kidney_abnormal.eq(0)
    groups['Kidney group; FIB4 missing']=x.base_masld.eq(1)&x.kidney_abnormal.eq(1)&x.fib4.isna()
    groups['Kidney group; SAFE missing']=x.base_masld.eq(1)&x.kidney_abnormal.eq(1)&x.safe.isna()
    for label,mask in groups.items():
        row=dict(period=period,stage=label,n=int(mask.sum()))
        for var in ['RIDAGEYR','BMXBMI','female','kidney_abnormal']:
            obs=mask&x[var].notna();row[var+'_n']=int(obs.sum());row[var]=float(np.average(x.loc[obs,var],weights=x.loc[obs,'analysis_weight'])) if obs.any() else np.nan
        chars.append(row)
    for label,mask in [('Analysis universe',universe),('Retained total',rem),('Native kidney group',x.base_masld.eq(1)&x.kidney_abnormal.eq(1)),('FIB4 missing in kidney group',x.base_masld.eq(1)&x.kidney_abnormal.eq(1)&x.fib4.isna()),('SAFE missing in kidney group',x.base_masld.eq(1)&x.kidney_abnormal.eq(1)&x.safe.isna()),('Adults without positive analysis weight',x.adult20.eq(1)&~universe)]:flow.append(dict(period=period,stage=label,n=int(mask.sum())))
    for var in ['RIDAGEYR','BMXBMI','LBXSASSI','LBXSATSI','LBXPLTSI','LBXSAL','LBXSTP','LBXSCR','URDACT','DIQ010','LBXGH']:
        mask=x.base_masld.eq(1)&x.kidney_abnormal.eq(1)
        flow.append(dict(period=period,stage='Missing component: '+var,n=int((mask&x[var].isna()).sum())))
pd.DataFrame(flow).to_csv(out/'selection_counts.csv',index=False)
pd.DataFrame(chars).to_csv(out/'selection_characteristics.csv',index=False)
counts={}
for scope,mask in [('late_all',late),('late_universe',late&d.analysis_universe.eq(1)),('late_masld',late&d.base_masld.eq(1))]:
    counts[scope]=dict(n=int(mask.sum()),negative_albumin_predictions=int((mask&d.urine_negative_prediction.eq(1)).sum()),below_detection=int((mask&d.URDUMALC.eq(1)).sum()))
(out/'preparation_audit.json').write_text(json.dumps(counts,indent=2),encoding='utf-8')
print(pd.DataFrame(trans).query('old != new and n > 0').to_string(index=False));print(counts)
