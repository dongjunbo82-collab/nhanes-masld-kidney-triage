from pathlib import Path
import numpy as np
import pandas as pd
d=pd.read_csv('data/processed/masld_kidney.csv')
assert (d.vcte_reliable==((d.LUAXSTAT==1)&(d.LUANMVGP>=10)&(d.LUXSIQRM<30)&d.LUXSMED.notna()&d.LUXCAPM.notna())).all()
out=Path('outputs/sensitivity')
def rows(name):
    a=pd.read_csv(out/f'clinical_{name}.csv')
    return a[a.period==period].values
def check(x,y):
    assert abs(float(x.split()[0])-y)<.051,(x,y)
for (p,x),period in zip(d.groupby('period'),['Earlier','Later']):
    a=x.query('base_masld==1')
    k=a.query('kidney_abnormal==1').dropna(subset=['fib4'])
    b=k.dropna(subset=['safe'])
    missing=b[b.LBXGH.isna()]
    assert len(missing)==1 and missing.DIQ010.iloc[0]==2 and missing.LUXSMED.iloc[0]<8
    z=b.dropna(subset=['LBXGH'])
    band=(z.RIDAGEYR>=65)&(z.fib4>=1.3)&(z.fib4<2)
    hit=band&(z.LUXSMED>=8)
    loss=1000*z.analysis_weight[hit&(z.safe<100)].sum()/z.analysis_weight.sum()
    assert (len(z),band.sum(),hit.sum(),(hit&(z.safe>=100)).sum(),round(loss,1))==((702,143,32,29,3.6) if period=='Earlier' else (371,95,21,12,20.4))
    zeros = x.ALQ121.eq(0)
    assert zeros.sum() == (1638 if period=='Earlier' else 836)
    assert x.loc[zeros, 'alcohol_g_day'].eq(0).all()
    assert x.analysis_weight.eq(0).sum() == (1260 if period=='Earlier' else 449)
    assert (x.loc[x.analysis_universe==1,'analysis_weight']>0).all()
    for _,rule,h,n,u,v,s in rows('age'):
        z=k
        if rule=='Older':z=k[k.RIDAGEYR>=65]
        if rule =='CAP 274':z=k[k.LUXCAPM>=274]
        r=(z.RIDAGEYR>=65)&(z.fib4>=1.3)&(z.fib4<2)
        y=z.LUXSMED>=h
        w=z.analysis_weight
        assert n==f'{len(z)}/{y.sum()}'
        check(u,1000*w[r].sum()/w.sum())
        check(v,1000*w[r&y].sum()/w.sum())
        check(s,-100*w[r&y].sum()/w[y].sum())
    for _,cell,n,share,*rest in rows('cross'):
        f,g=map(int,cell.split('/'))
        q=b[((b.safe>=0)==g)&((b.fib4>=1.3)==f)]
        assert len(q)==n
        check(share,100*q.analysis_weight.sum()/b.analysis_weight.sum())
        for h,val in zip([8,10,12],rest):
            check(val,100*np.average(q.LUXSMED>=h,weights=q.analysis_weight))
    if (out/'aohep_members.csv').exists():
        t=pd.read_csv(out/'aohep_members.csv').query('period==@p')
        assert x.SEQN.is_unique and t.SEQN.is_unique
        overlap=[len(set(v.SEQN)&set(t.SEQN)) for v in (a,k,b)]
        assert [len(t),*overlap]==([2785,2648,556,550] if period=="Earlier" else [1757,1511,287,286])
        prior=x[x.SEQN.isin(t.SEQN)&x.kidney_abnormal.eq(1)]
        for _,rule,n,events,u,v in rows('prior'):
            z=prior if rule=='Age >65' else prior.dropna(subset=['safe'])
            assert n==len(z) and events==z.lsm_ge8.sum()
            selected=(z.fib4>=np.where(z.RIDAGEYR>65,2.,1.3)) if rule=='Age >65' else (z.safe>=0)
            change=selected.astype(int)-(z.fib4>=1.3).astype(int)
            check(u,1000*np.average(change,weights=z.analysis_weight))
            check(v,1000*np.average(change*z.lsm_ge8,weights=z.analysis_weight))
    assert not x.loc[x.ALQ130.isin([777,999]),'alcohol_g_day'].notna().any()
    for j,g in enumerate([b,b.query('RIDAGEYR>=65 & 1.3<=fib4<2')],1):
        fig=pd.read_csv(out/f'Figure_{j}_source_data.csv')
        fixed=(g.fib4>=1.3).astype(int)
        alt=(g.fib4>=np.where(g.RIDAGEYR>=65,2.,1.3)).astype(int)
        high=(g.safe>=100).astype(int)
        rules=dict(fixed=fixed,alt=alt,low=(g.safe>=0).astype(int),high=high,seqrule=alt+(fixed-alt)*high)
        for _,v,n,selected,pos,u,t,risk in fig[fig.period==period].values:
            r=rules[v]
            assert (len(g),r.sum(),(r*g.lsm_ge8).sum())==(n,selected,pos)
            for a1,a2 in zip([u,t,risk],[r,r*g.lsm_ge8,(1-r)*g.lsm_ge8]):
                check(a1,1000*np.average(a2,weights=g.analysis_weight))
        if j==1:
            for _,h,v,ref,u,t in rows('contrast'):
                diff=rules[v]-rules[ref]
                check(u,1000*np.average(diff,weights=g.analysis_weight))
                check(t,1000*np.average(diff*(g.LUXSMED>=h),weights=g.analysis_weight))
    pool=x.query('analysis_universe==1 & vcte_reliable==1 & LUXCAPM>=248 & cmrf_any==1 & masld_alcohol!=0 & no_active_viral==1 & kidney_abnormal==1').dropna(subset=['fib4'])
    for _,scope,v,n,ev,u,t in rows('alcohol'):
        g=k if scope=='Primary' else pool
        if v=='older':g=g[g.RIDAGEYR>=65]
        if v in ['low','high']:g=g.dropna(subset=['safe'])
        assert len(g)==n and g.lsm_ge8.sum()==ev
        r=(g.safe>=(100 if v=='high' else 0)) if v in ['low','high'] else (g.fib4>=np.where(g.RIDAGEYR>=65,2.,1.3))
        diff=r.astype(int)-(g.fib4>=1.3).astype(int)
        check(u,1000*np.average(diff,weights=g.analysis_weight))
        check(t,1000*np.average(diff*g.lsm_ge8,weights=g.analysis_weight))
    g=a.query('RIDAGEYR>=65').dropna(subset=['kidney_abnormal','fib4'])
    def burden(s):
        return np.average(1000*((s.fib4>=1.3)&(s.fib4<2))*s.lsm_ge8,weights=s.analysis_weight)
    def contrast(s):return burden(s[s.kidney_abnormal==1])-burden(s[s.kidney_abnormal==0])
    vals=rows('older')[0]
    check(vals[3],contrast(g))
    check(vals[4],sum(contrast(t)*t.analysis_weight.sum()/g.analysis_weight.sum() for _,t in g.groupby(g.RIDAGEYR>=75)))
    for _,mode,kn,v,n,ev,aa,dd in rows('topcode'):
        tmp=a.copy()
        age=tmp.RIDAGEYR.replace(80,85) if mode!='Primary' else tmp.RIDAGEYR
        if mode=='Joint':
            female=tmp.RIAGENDR.eq(2)
            cr=tmp.LBXSCR/np.where(female,.7,.9)
            eg=142*np.minimum(cr,1)**np.where(female,-.241,-.302)*np.maximum(cr,1)**-1.2*.9938**age*np.where(female,1.012,1)
            tmp['kidney_abnormal']=((eg<60)|(tmp.URDACT>=30)).astype(int)
        tmp['score']=age*tmp.LBXSASSI/(tmp.LBXPLTSI*np.sqrt(tmp.LBXSATSI))
        tmp['risk']=tmp.safe+2.97*(age-tmp.RIDAGEYR)
        tmp=tmp[tmp.kidney_abnormal==1]
        assert len(tmp)==kn
        tmp=tmp.dropna(subset=['fib4'] if v in ['Older','Adapted'] else ['fib4','safe'])
        if v=='Older':tmp=tmp[tmp.RIDAGEYR>=65]
        assert len(tmp)==n and tmp.lsm_ge8.sum()==ev
        fixed=tmp.score>=1.3
        adj=tmp.score>=np.where(tmp.RIDAGEYR>=65,2.,1.3)
        rule={'Older':adj,'Adapted':adj,'SAFE 0':tmp.risk>=0,'SAFE 100':tmp.risk>=100,'Sequential':adj|(fixed&(tmp.risk>=100))}[v]
        change=rule.astype(int)-fixed.astype(int)
        check(aa,1000*np.average(change,weights=tmp.analysis_weight))
        check(dd,1000*np.average(change*tmp.lsm_ge8,weights=tmp.analysis_weight))
    for _,mode,n,band,selected,pos,aa,dd in rows('bandcheck'):
        if mode =='Joint':continue
        tmp=pool.dropna(subset=['safe']) if mode=='Expanded' else b
        if mode=='CAP 274':tmp=tmp[tmp.LUXCAPM>=274]
        flag=(tmp.RIDAGEYR>=65)&(tmp.fib4>=1.3)&(tmp.fib4<2)
        keep=tmp.safe>=100
        lost=flag&~keep
        assert (len(tmp),flag.sum(),(flag&keep).sum())==(n,band,selected)
        assert pos==str(int(tmp.lsm_ge8[flag&keep].sum()))+'/'+str(int(tmp.lsm_ge8[flag].sum()))
        check(aa,-1000*np.average(lost,weights=tmp.analysis_weight))
        check(dd,-1000*np.average(lost*tmp.lsm_ge8,weights=tmp.analysis_weight))
print('PASS: strategy and sensitivity point estimates including age and alcohol scenarios')

for path in Path("outputs").rglob("*.csv"):
    if not {"ci_low","ci_high"}.issubset(pd.read_csv(path,nrows=0).columns):
        continue
    data=pd.read_csv(path)
    assert data.ci_low.isna().equals(data.ci_high.isna()), path
    valid=data.ci_low.notna()
    assert (data.ci_low[valid]<data.ci_high[valid]).all(), path
    if "se" in data:
        assert not (valid & (data.se < 1e-12)).any(), path
a=pd.read_csv("outputs/masld_kidney/sensitivity_analysis.csv")
a=a[(a.period.str.startswith("August")) & (a.subgroup=="eGFR<60 component") &
    (a.outcome=="LSM >=8 kPa") & (a.strategy=="SAFE >=0")]
for metric,expected in [("Sensitivity",1),("Missed cases per 1000",0)]:
    row=a[a.metric==metric]
    assert len(row)==1 and row.n.iloc[0]==184 and row.events.iloc[0]==32
    assert np.isclose(row.estimate.iloc[0],expected) and row.ci_low.isna().all()
print("PASS: numeric confidence intervals and observed boundary estimates")
