"""Supplementary multiple-testing checks. Source estimates remain unchanged."""
from pathlib import Path
import pandas as pd,numpy as np
def adjust(p):
 p=np.asarray(p); order=p.argsort();q=np.zeros(len(p))
 assert np.all((p>=0)&(p<=1))
 q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
 return q
def read(n):return pd.read_csv(next(Path('../results/tables').glob(n+'*.csv')))
output=Path('../results/sensitivity');output.mkdir(exist_ok=True)
for name,pat,col,denom in [('Mediation','two_step','pval_mediation',31),('Reverse','nmr_10metabolites_reverse','rev_pval_ivw',20),('KPMP','kpmp_pseudobulk','pval_mwu',51)]:
 d=read(pat);assert len(d)==denom;d['BH_sensitivity_q']=adjust(d[col])
 if name=='Mediation':
  d['indirect_CI_lower']=d.beta_mediated-1.96*d.se_mediated
  d['indirect_CI_upper']=d.beta_mediated+1.96*d.se_mediated
  assert np.allclose(d.beta_mediated,d.beta1_prot_to_met*d.beta2_met_to_out)
 print(name,denom,(d[col]<.05).sum(),(d.BH_sensitivity_q<.05).sum())
 d.to_csv(output/(name+'_BH.csv'),index=False,encoding='utf-8-sig')
mr=read('master_mr')
for _,g in mr.groupby('domain'):
 assert np.allclose(g.fdr_bh,adjust(g.pval_mr))
assert np.allclose(mr.beta_mr/mr.se_mr,mr.z_mr)
t=read('nmr_10metabolites_forward')
assert np.allclose(t.fdr_ivw,adjust(t.pval_ivw_re))
assert pd.read_csv('../data/processed/metabolite_instruments.csv').rsid.nunique()==317
allpairs=pd.MultiIndex.from_product([mr.exposure.unique(),mr.outcome.unique()],names=['exposure','outcome'])
p=mr.set_index(['exposure','outcome']).reindex(allpairs)
p['coverage']=np.where(p.beta_mr.isna(),'unavailable','reported')
p.to_csv(output/'MR_coverage.csv',encoding='utf-8-sig')
print('Confirmed supplied BH estimates and matrix coverage',p.coverage.value_counts())
