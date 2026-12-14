from pathlib import Path
import runpy,sys,pandas as pd
root=Path(sys.argv[1])
build=runpy.run_path(str(root/'scripts/02_build_cohort.py'))['build_cycle']
d=pd.read_csv('data/processed/masld_kidney.csv').set_index('SEQN')
assert d.index.is_unique
flags=[]
for p,n in zip(['2017-2020','2021-2023'],[2785,1757]):
 z=build(p).set_index('SEQN')
 y=z.query('adult & valid_vcte & complete_fib4 & masld_formal')
 assert len(y)==n and y.index.is_unique and y.index.isin(d.index).all()
 a=d.loc[y.index]
 assert (a.analysis_universe==1).all() and (a.fib4-y.fib4).abs().max()<1e-9
 flags.append(a[['period']].reset_index())
 print(p,n,a.kidney_abnormal.value_counts(dropna=False),a.safe.isna().sum())
pd.concat(flags).to_csv('outputs/sensitivity/aohep_members.csv',index=False)
