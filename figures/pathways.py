from frame import *
from ukart import icon
def f1():
 def p(a,i,w,h):
  if not i:
   xs=[57,185,313,441]
   for j,(t,s,c) in enumerate(zip(['Prediction priors','Genetic instruments','Outcome screening','Kidney tissue'],['plasma','dna','kidney','biopsy'],[teal,teal,blue,blue])):
    x=xs[j]
    icon(a,s,x,54,58);mid(a,x,99,t,6.85,c,True)
    if j<3:arrow(a,x+37,54,x+91,54,muted)
    for k,string0 in enumerate([['UK Biobank PANEL model','19 proteins','10 NMR metabolites'],['17 proteins with cis-pQTLs','549 metabolite–SNP pairs','317 distinct variants'],['11 renal outcomes','5 brain and heart outcomes','254 protein–outcome estimates'],['KPMP, 29 donors','172,847 nuclei','GSE142025, 36 biopsies']][j]):mid(a,x,114+11*k,string0,6.05)
   line(a,0,151,w,151)
   tx(a,2,165,'Analysis',6.45,ink,True);tx(a,140,165,'Available comparisons',6.45,ink,True);tx(a,355,165,'Evidence check',6.45,ink,True)
   for j,(lab,es,nt) in enumerate([('Protein instruments','61 CKDGen, 112 FinnGen and 81 cross-organ tests','ST16 instruments and deCODE assays'),('Metabolites','80 forward and 20 reverse estimates','31 two-step estimates'),('Kidney expression','17 transcripts in 16 cell classes','16 genes in independent biopsies'),('Drug annotations','6 selected proteins, 15 named drug entries','Target and action type')]):
    y=182+j*16
    if j%2==0:box(a,0,y-7,w,14,light)
    tx(a,2,y,lab,6.25,ink,True);tx(a,140,y,es,6.2);tx(a,355,y,nt,6.2)
  else:
   rt(a,w-1,5,'Hypothesis from summary data',6.2,muted,True)
   for x,ic,name,txt in [(64,'protein','Circulating TNFSF10','Genetically proxied exposure'),(252,'lipid','VLDL traits','Lipid content and particle size'),(440,'kidney','Albuminuria','Urinary albumin-to-creatinine ratio')]:
    icon(a,ic,x,58,66);mid(a,x,104,name,6.95,ink,True);mid(a,x,116,txt,6.05,muted)
   for x,s,co in [(104,'Step 1     β < 0',blue),(293,'Step 2     β > 0',rust)]:
    arrow(a,x,58,x+107,58,co,'--',1.25)
    mid(a,x+53,46,s,6.55,co,True)
   line(a,64,125,64,137,blue,.81)
   line(a,64,137,440,137,blue,.9);arrow(a,440,137,440,124,blue)
   mid(a,252,149,'Total TNFSF10–uACR association     β = −0.0416     FDR = 0.0066',6.25,blue,True)
   line(a,0,165,w,165)
   for xx,ic,s,s2,s3 in [(0,'tubule','Kidney tissue','Local expression provides','cellular context.'),(173,'protein','Target annotations','MMP7 and ITGAV links','require functional tests.'),(346,'brain','Other organs','No extra-renal association','met the domain FDR threshold.')]:
    icon(a,ic,xx+20,198,37)
    tx(a,xx+45,183,s,6.4,ink,True);tx(a,xx+45,197,s2,6.1);tx(a,xx+45,208,s3,6.1)
   tx(a,1,232,'Dashed arrows denote proposed intermediate steps. The solid connector shows a total genetic association.',6.3,muted)
 figure('F1',[243,240],['From renal prediction features to genetic and tissue analyses','Candidate pathway linking TNFSF10, VLDL traits and albuminuria'],p,'Study design and proposed lipid pathway','a, Candidates from the renal outcome in a published UK Biobank analysis were matched to genetic instruments. CKB and TSHB lacked matched primary cis instruments. The 549 metabolite–variant pairs include shared variants. Separate analyses examined protein associations, metabolites, kidney tissue and drug annotations. b, Mendelian randomisation (MR) estimates motivate a possible indirect pathway through very-low-density lipoprotein (VLDL) traits. Higher proxied TNFSF10 was associated with lower VLDL traits, and higher VLDL traits with higher uACR. The total association uses the single-variant estimate. Dashed arrows indicate modelled links, without evidence of a molecular interaction or an intervention effect. KPMP, Kidney Precision Medicine Project. FDR, false discovery rate.','研究流程与 TNFSF10–VLDL–白蛋白尿机制假说')
def f4():
 m=med.copy();m['q']=bh(m.pval_mediation)
 b=m[(m.protein=='TNFSF10')&(m.outcome=='CKDGen_uACR')]
 t=rv.copy();t['q']=bh(t.rev_pval_ivw)
 f=ft[ft.outcome=='CKDGen_uACR'].set_index('metabolite')
 r=t[t.reverse_exposure=='CKDGen_uACR'].set_index('metabolite')
 def p(a,i,w,h):
  if not i:
   for x,tt,cc in [(82,'Metabolite to uACR',teal),(306,'uACR to metabolite',blue)]:
    tx(a,x,23,tt,6.65,cc,True);line(a,x,31,x+192,31,cc,1)
    tx(a,x,41,'IVW β (95% CI)',6.2)
   for x,tt in zip([214,274,444,499],['SNPs','FDR','P','BH q']):rt(a,x,41,tt,6.2,ink,True)
   tx(a,1,41,'Metabolite',6.2,ink,True)
   fx=scale(a,82,51,101,166,[-.05,0,.05,.1,.15,.2])
   gx=scale(a,306,51,110,166,[-.2,0,.2,.4,.6,.8])
   for j,n in enumerate(mets):
    y=60+16.5*j
    a1=f.loc[n];a2=r.loc[n];hit=a1.fdr_ivw<.05
    if n.startswith('VLDL'):box(a,0,y-7.5,w,15,mint)
    tx(a,1,y,n,6.25,ink,hit)
    ci(a,fx,y,*(a1.beta_ivw_re+np.array([-1.96,0,1.96])*a1.se_ivw_re),teal if hit else muted,2.25,'D' if hit else 'o')
    ci(a,gx,y,*(a2.rev_beta_ivw+np.array([-1.96,0,1.96])*a2.rev_se_ivw),blue)
    rt(a,214,y,int(a1.n_snps),6.3)
    rt(a,274,y,pv(a1.fdr_ivw),6.25,teal if hit else ink,hit)
    rt(a,444,y,pv(a2.rev_pval_ivw),6.25);rt(a,499,y,pv(a2.q),6.25)
   dot(a,4,243,2.3,teal,k='D');tx(a,11,243,'Forward FDR < 0.05',6.2)
   dot(a,109,243,2.3,muted);tx(a,116,243,'Other forward estimates',6.2)
   dot(a,230,243,2.3,blue);tx(a,237,243,'Reverse estimates, 57 uACR instruments',6.2)
   tx(a,0,260,'The directions use different effect scales. None of the 20 reverse tests passed the additional BH correction.',6.2,muted)
  else:
   for x,tt in zip([1,88,151,187,369,428,500],['Mediator','Step 1 β','Step 2 β','Indirect β (95% CI)','Share','P','BH q']):
    (tx if x in (1,187) else rt)(a,x,24,tt,6.2,ink,True)
   fx=scale(a,187,35,133,83,[-.016,-.012,-.008,-.004,0])
   for j,u in enumerate(b.itertuples()):
    y=46+j*20
    if u.q<.05:box(a,0,y-8,w,16,mint)
    tx(a,1,y,u.mediator_metabolite,6.4,ink,u.q<.05)
    rt(a,88,y,fmt(u.beta1_prot_to_met,4),6.2);rt(a,151,y,fmt(u.beta2_met_to_out,4),6.2)
    ci(a,fx,y,*(u.beta_mediated+np.array([-1.96,0,1.96])*u.se_mediated),teal if u.q<.05 else muted,2.65,'D' if u.q<.05 else 'o')
    rt(a,369,y,f'{u.mediation_pct:.2f}%',6.3,ink,True)
    rt(a,428,y,f'{u.pval_mediation:.4f}',6.2);rt(a,500,y,f'{u.q:.4f}',6.2,teal if u.q<.05 else ink,u.q<.05)
   tx(a,0,146,'Step 1 links TNFSF10 to the mediator. Step 2 links the mediator to uACR. Each share uses the same total effect.',6.25)
   tx(a,0,160,'Diamonds mark BH q < 0.05 across the 31 reported models. The four shares come from separate fits and cannot be summed.',6.25,muted)
 figure('F4',[269,170],['Genetic associations in both directions for ten metabolites and uACR','Indirect effects of TNFSF10 on uACR through individual mediators'],p,'Metabolite associations and modelled indirect effects','a, Random-effects inverse-variance weighted (IVW) coefficients with normal-approximation 95% confidence intervals (CI). Forward false discovery rates (FDR) were evaluated across 80 tests. Reverse q values use an additional Benjamini–Hochberg (BH) adjustment across 20 reported tests. Shading identifies the VLDL traits. Failure to detect a reverse association cannot establish direction. b, All four reported TNFSF10–uACR models. Indirect effects are products of the step coefficients. CIs use supplied standard errors for indirect effects, not proportions. Share is the indirect effect divided by the total effect. Additional q values adjust all 31 reported mediation tests and do not correct for previous feature selection.','代谢物双向关联与中介效应')
if __name__=='__main__':
 for fn in [f1,f4]:
  if len(sys.argv)==1 or fn.__name__ in sys.argv:fn()
