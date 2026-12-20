from frame import *
def f2():
 d=mr.set_index(['exposure','outcome'])
 def p(a,i,w,h):
  if i==0:
   X=69;dx=26.96;dy=15.35;y0=91
   def x(j):return X+dx*j+(j>=4)*4+(j>=11)*4
   for start,n,t,c in [(0,4,'Kidney function',teal),(4,7,'Kidney diagnoses and procedures',blue),(11,5,'Brain and heart',violet)]:
    line(a,x(start)-12,30,x(start+n-1)+12,30,c,1.2)
    mid(a,(x(start)+x(start+n-1))/2,22,t,6.65,c,True)
   for j,v in enumerate(outnames):tx(a,x(j)-1,80,v.replace('hippocampus','hippoc.').replace('AD / dementia','AD/dementia'),6.15,ink,False,'left',63)
   tx(a,1,74,'Protein',6.5,ink,True)
   for k,pr in enumerate(proteins):
    y=y0+k*dy;tx(a,1,y,pr,6.35,ink,k<3)
    for j,o in enumerate(ends):
     if (pr,o) in d.index:
      r=d.loc[(pr,o)]
      heat(a,x(j),y,dx,dy,r.z_mr,4,2 if r.fdr_bh<.05 else int(r.pval_mr<.05))
     else:heat(a,x(j),y,dx,dy,0,missing=True)
   tx(a,0,354,'MR Z score',6.4,ink,True)
   bar(a,50,351,135,div,[(0,'−4'),(.25,'−2'),(.5,'0'),(.75,'2'),(1,'4')])
   hkey(a,216,354);heat(a,396,354,14,11,0,missing=True);tx(a,407,354,'No estimate',6.2)
  else:
   for j,(x,s) in enumerate(zip([2,139,235,339,443],['Analysis domain','Estimates','Nominal P < 0.05','FDR < 0.05','Minimum FDR'])):
    (tx if not j else mid)(a,x,23,s,6.3,ink,True)
   for j,oset in enumerate([ends[:4],ends[4:11],ends[11:]]):
    sub=mr[mr.outcome.isin(oset)];y=39+j*16
    box(a,0,y-7,w,14,[mint,ice,'#F1ECF4'][j])
    tx(a,2,y,domains[j],6.35,ink,True)
    for xx,n in zip([139,235,339,443],[f'{len(sub)} / {17*len(oset)}',sum(sub.pval_mr<.05),sum(sub.fdr_bh<.05),f'{sub.fdr_bh.min():.4f}']):mid(a,xx,y,n,6.35,ink,True)
   tx(a,1,91,'Nominal counts include estimates meeting the false discovery rate (FDR) criterion. Grey slashes indicate 18 unavailable pairs.',6.25,muted)
 figure('F2',[374,98],['Associations of 17 circulating proteins with 16 outcomes','Test coverage and multiplicity by domain'],p,'Protein associations across kidney, brain and heart outcomes','a, Signed Wald-ratio Z scores for 254 of 272 possible pairs. Diamonds indicate Benjamini–Hochberg false discovery rate (FDR) below 0.05 within the relevant domain. Open circles indicate nominal two-sided P < 0.05 only. Grey slashes denote unavailable estimates. Positive Z indicates a higher value of the named trait or higher log odds of a binary outcome. b, The denominators include all planned pairs. The three FDR-supported estimates were confined to CKDGen. L. and R. hippoc., left and right hippocampal volumes. AD, Alzheimer disease. WMH, white matter hyperintensity. uACR, urinary albumin-to-creatinine ratio. eGFR, estimated glomerular filtration rate.','蛋白与肾脏、脑和心脏结局全景')
def f3():
 def p(a,i,w,h):
  sel=[ends[:4],ends[4:11]][i];sub=mr[mr.outcome.isin(sel)&(mr.pval_mr<.05)].sort_values(['outcome','pval_mr'])
  t=bool(i);ticks=[.2,.5,1,2,5,10] if t else [-.08,-.04,0,.04,.08]
  for x,s in zip([1,66,151],['Protein','Outcome','Odds ratio' if t else 'MR coefficient']): tx(a,x,23,s,6.3,ink,True)
  for x,s in zip([409,453,501],['OR (95% CI)' if t else 'β (95% CI)','P','FDR']):rt(a,x,23,s,6.25,ink,True)
  fx=scale(a,150,33,139,h-67,ticks,t)
  for j,(_,r) in enumerate(sub.iterrows()):
   y=42+16*j;hit=r.fdr_bh<.05;c=teal if hit else blue
   if hit:box(a,0,y-7.4,w,14.8,mint)
   tx(a,1,y,r.exposure,6.25,ink,hit);tx(a,66,y,label[r.outcome],6.2)
   v=r.beta_mr+np.array([-1.96,0,1.96])*r.se_mr
   if t:v=np.exp(v)
   ci(a,fx,y,*v,c,2.4,'D' if hit else 'o')
   lo,u,hi=[(fmt(vv,2 if t else 4) if t or abs(vv)>.00005 else f'{vv:.1e}') for vv in v]
   rt(a,409,y,f'{u} ({lo}, {hi})',6.05,ink,hit);rt(a,453,y,pv(r.pval_mr),6.1);rt(a,501,y,pv(r.fdr_bh),6.1,c,hit)
  tx(a,1,h-6,('Diamonds mark FDR < 0.05. Circles indicate nominal associations only. The dashed line marks zero.' if not i else 'Odds ratios use a logarithmic scale. The dashed line marks one. No FinnGen estimate met the FDR criterion.'),6.1,muted)
 figure('F3',[280,185],['CKDGen kidney traits with nominal P < 0.05','FinnGen clinical outcomes with nominal P < 0.05'],p,'Renal associations on continuous and odds-ratio scales','a, All 13 of 61 CKDGen estimates with nominal two-sided P < 0.05, on the reported trait scales. eGFR decline is adjusted for diabetes. b, All 7 of 112 nominal FinnGen associations. Transplant denotes transplant status. Points and lines show Wald ratios and 95% confidence intervals (CI) calculated as β ± 1.96 standard errors, exponentiated for odds ratios (OR). False discovery rates (FDR) were calculated within the full CKDGen and FinnGen domains. The figure is selected on nominal significance. The association matrix includes all available pairs.','肾脏连续性状与临床结局森林图')
def s1():
 d=get('ukbppp_st16');r=get('decode_soma')
 def p(a,i,w,h):
  if i==0:
   for x,s in zip([1,86,149,218,292,358,432,488],['Protein','eGFRcrea','uACR','Transplant','DKD','AD / dementia','WMH volume','SNPs']):
    (tx if x==1 else mid)(a,x,23,s,6.2,ink,True)
   for j,g in enumerate(d.protein.unique()):
    y=42+17*j;tx(a,1,y,g,6.3,ink,True)
    b=d[d.protein==g].set_index('outcome')
    for x,o in zip([86,149,218,292,358,432],[ends[k] for k in [0,2,10,6,11,12]]):
     row=b.loc[o];z=row.beta_ivw_re/row.se_ivw_re
     heat(a,x,y,58,16,z,5)
     mid(a,x,y,fmt(z,2),6.1,ink if abs(z)<3.1 else white,row.pval_ivw_re<.05)
     if row.pval_ivw_re<.05:box(a,x-28.5,y-7.5,57,15,'none',ink,.85)
    ns=b.n_cond_snps;mid(a,488,y,str(ns.min()) if ns.min()==ns.max() else f'{ns.min()}–{ns.max()}',6.3)
   tx(a,1,202,'IVW Z score',6.3,ink,True);bar(a,53,199,118,div,[(0,'−5'),(.5,'0'),(1,'5')])
   box(a,205,198,13,9,'none',ink,.85);tx(a,224,203,'Nominal P < 0.05, unadjusted for the 54 tests',6.2)
  elif i==1:
   for j,(x,s) in enumerate(zip([1,65,147,222,302,373,435,500],['Protein','Outcome','SNPs','IVW P','Median P','Q test P','Egger P','IVW β'])):
    (tx if j<2 else rt)(a,x,21,s,6.25,ink,True)
   for j,row in enumerate(d[d.pval_ivw_re<.05].itertuples()):
    y=37+14*j
    if j%2==0:box(a,0,y-6.6,w,13.2)
    tx(a,1,y,row.protein);tx(a,65,y,label[row.outcome])
    for x,s in zip([147,222,302,373,435,500],[row.n_cond_snps,pv(row.pval_ivw_re),pv(row.pval_wm),pv(row.q_het_pval),pv(row.egger_intercept_pval),fmt(row.beta_ivw_re,4)]):rt(a,x,y,s,6.15)
   tx(a,1,h-6,'NA denotes an unavailable test. A two-variant model cannot estimate the MR-Egger intercept with residual degrees of freedom.',6.1,muted)
  else:
   for j,(x,s) in enumerate(zip([1,67,148,242,339,422,500],['Protein','Outcome','Shared variant','UKB-PPP OR','deCODE OR','UKB-PPP P','deCODE P'])):
    (tx if j<3 else rt)(a,x,22,s,6.25,ink,True)
   for j,row in enumerate(r.itertuples()):
    us=mr[(mr.exposure==row.exposure)&(mr.outcome==row.outcome)].iloc[0];y=39+j*15
    assert row.rsid==us.SNP
    if row.pval_mr<.05:box(a,0,y-7,w,14,ice)
    tx(a,1,y,row.exposure);tx(a,67,y,label[row.outcome]);tx(a,148,y,row.rsid,6.1)
    for x,u in zip([242,339,422,500],[fmt(us.OR),fmt(row.OR),pv(us.pval_mr),pv(row.pval_mr)]):rt(a,x,y,u,6.25,ink,row.pval_mr<.05)
   tx(a,1,h-6,'The shared variant and FinnGen outcome are reused. Similar P values represent a cross-platform sensitivity check.',6.2,muted)
 figure('S1',[219,157,137],['Conditional multi-variant instruments in UKB-PPP','Sensitivity tests for nominal conditional associations','Cross-platform estimates using the same outcome association'],p,'Sensitivity to instrument selection and assay platform','a, All 54 combinations in the conditional UKB-PPP ST16 table. Cells show signed random-effects inverse-variance weighted (IVW) Z scores. SNPs indicate the number of conditional variants per outcome. b, Eight pairs with nominal two-sided IVW P < 0.05. Median, weighted median. Q, Cochran heterogeneity test. Egger, MR-Egger intercept test. IVW coefficients are in the original outcome units, including log odds for binary outcomes. c, Six estimates from two protein assay platforms. Shading marks nominal P < 0.05 on both platforms. Both estimates use the same variant and FinnGen association, limiting independent inference.','工具变量与跨平台敏感性核对')
if __name__=='__main__':
 for func in (f2,f3,s1):func()
