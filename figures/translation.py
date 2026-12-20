from frame import *
from ukart import icon
def s2():
 def p(a,i,w,h):
  if not i:
   icon(a,'kidney',58,67,66);icon(a,'brain',247,44,46);icon(a,'heart',247,108,45)
   mid(a,58,112,'Renal disease',6.5,ink,True)
   for y,tt,rr,c in [(44,'Dementia',.396,violet),(108,'Heart failure',.281,blue)]:
    line(a,96,67,134,y,c,1.15);line(a,134,y,216,y,c,1.15)
    mid(a,171,y-9,tt,6.25,c,True);mid(a,171,y+10,'r = '+fmt(rr),6.5,ink,True)
   line(a,282,21,282,127)
   tx(a,297,27,'Exploratory genetic analysis',6.7,ink,True)
   for j,(lab,v) in enumerate([('Plasma protein assays',17),('Brain and heart outcomes',5),('Available tests','81 / 85'),('Nominal P < 0.05',5),('FDR < 0.05',0)]):
    y=47+j*17
    if j%2==0:box(a,294,y-7,208,14,light)
    tx(a,298,y,lab,6.3);rt(a,497,y,v,6.4,teal if j==4 else ink,True)
   tx(a,0,142,'Lines show correlations in feature importance scores across diseases. These are not correlations in individual risks.',6.15,muted)
  elif i==1:
   sub=mr[mr.outcome.isin(ends[11:])&(mr.pval_mr<.05)]
   for j,(df,y,tt,ticks,lg) in enumerate([(sub[sub.OR.isna()],20,'WMH volume, β',[-.8,-.6,-.4,-.2,0,.2],False),(sub[sub.OR.notna()],103,'AD / dementia, odds ratio',[.6,.8,1,1.2,1.4],True)]):
    for x,s in zip([1,83,377,436,497],['Protein',tt,'Estimate (95% CI)','P','FDR']):(tx if x<100 else rt)(a,x,y,s,6.25,ink,True)
    f=scale(a,84,y+10,175,22*len(df),ticks,lg)
    for k,row in enumerate(df.itertuples()):
     yy=y+21+22*k;v=row.beta_mr+np.array([-1.96,0,1.96])*row.se_mr
     if lg:v=np.exp(v)
     co=violet if lg else blue
     tx(a,1,yy,row.exposure,6.35,ink,True);ci(a,f,yy,*v,co,2.4)
     rt(a,377,yy,f'{fmt(v[1])} ({fmt(v[0])}, {fmt(v[2])})',6.25)
     rt(a,436,yy,f'{row.pval_mr:.4f}',6.2);rt(a,497,yy,fmt(row.fdr_bh),6.2)
   tx(a,0,h-6,'No nominal associations were observed for left or right hippocampal volume or for heart failure.',6.15,muted)
  else:
   icon(a,'protein',43,52,51);mid(a,43,87,'ITGAV',6.6,ink,True)
   for k,(xx,s,t) in enumerate([(160,'uACR','CKDGen_uACR'),(353,'WMH volume','BIG40_WMH_Volume')]):
    row=mr[(mr.exposure=='ITGAV')&(mr.outcome==t)].iloc[0]
    co=[teal,blue][k];box(a,xx-36,22,182,63,[mint,ice][k])
    tx(a,xx-26,35,s,6.6,co,True);tx(a,xx-26,52,'β = '+fmt(row.beta_mr,4)+'      FDR = '+fmt(row.fdr_bh,4),6.3)
    tx(a,xx-26,70,['Meets the renal FDR threshold','Nominal association only'][k],6.2,ink,True)
   line(a,72,51,115,51,muted,.9,'--')
   tx(a,0,h-7,'These estimates use different trait scales. A shared direction cannot establish mediation or a common causal mechanism.',6.2,muted)
 figure('S2',[152,211,111],['Correlations in feature importance and cross-organ tests','Nominal associations among 81 extra-renal tests','Comparison of ITGAV associations across domains'],p,'Exploratory kidney, brain and heart associations','a, Pearson correlations of feature importance scores from the parent UK Biobank analysis motivated the follow-up tests. Lines are undirected. b, All estimates with two-sided P < 0.05 in this domain. Points show Wald ratios and lines their 95% confidence intervals (CI). Odds ratios use a log scale. The false discovery rate (FDR) was calculated across 81 available tests. c, The ITGAV association with urinary albumin-to-creatinine ratio (uACR) remained below the within-domain FDR threshold. The white matter hyperintensity (WMH) volume association did not. AD, Alzheimer disease.','肾脑心跨器官关联与证据边界')
def s3():
 d=get('drug_repurposing_6');geo=get('geo_gse').set_index('gene_symbol');kp=get('kpmp_pseudo')
 assert d.drug_name.notna().sum()==15
 def p(a,i,w,h):
  if not i:
   icon(a,'protein',32,45,43)
   icon(a,'tubule',213,45,44)
   tr=mpl.transforms.Affine2D().rotate_deg_around(389,45,-41)+a.transData
   a.add_patch(pa.FancyBboxPatch((367,36),44,18,boxstyle='round,pad=0,rounding_size=9',facecolor=ice,edgecolor=blue,lw=.85,transform=tr))
   a.add_patch(pa.Wedge((376,45),8.45,90,270,facecolor='#E3886E',edgecolor='none',transform=tr))
   a.add_patch(pa.Rectangle((376,36.55),13,16.9,facecolor='#E3886E',edgecolor='none',transform=tr))
   a.plot([374,402],[40,40],color='white',lw=1.1,transform=tr)
   a.plot([389,389],[36,54],color=blue,lw=.7,transform=tr)
   for x,t,l1,l2 in [(61,'Plasma protein','Genetic proxy for','circulating abundance'),(244,'Kidney transcript','Expression by disease','and tissue compartment'),(419,'Drug annotation','Recorded action','and study phase')]:
    tx(a,x,30,t,6.4,ink,True);tx(a,x,45,l1,6.2);tx(a,x,57,l2,6.2)
   for x in [178,353]:line(a,x,21,x,69)
   line(a,0,79,w,79)
   for j,(x,s) in enumerate(zip([1,69,160,296,388,499],['Target','Renal trait','MR estimate','MR FDR','Biopsy change','Three-group q'])):
    (tx if j<3 else rt)(a,x,94,s,6.25,ink,True)
   for j,(g,o) in enumerate([('FAP',ends[0]),('ITGAV',ends[2]),('MMP7',ends[10])]):
    row=mr[(mr.exposure==g)&(mr.outcome==o)].iloc[0];z=geo.loc[g];y=111+17*j
    if j!=1:box(a,0,y-7,w,14,light)
    tx(a,1,y,g,6.4,ink,True);tx(a,69,y,label[o]);tx(a,160,y,'β = '+fmt(row.beta_mr,4) if np.isnan(row.OR) else 'OR = '+fmt(row.OR,2))
    rt(a,296,y,fmt(row.fdr_bh,4),6.3,teal if row.fdr_bh<.05 else muted,True)
    rt(a,388,y,f'{z.diff_Adv_vs_Normal:+.3f}');rt(a,499,y,pv(z.fdr_kruskal))
   tx(a,0,165,'Biopsy change is the advanced diabetic nephropathy minus control mean on the log2 scale. The q value compares all three groups.',6.12,muted)
  elif i==1:
   for x,s in zip([2,71,238,362],['Target','Drug entry','Annotated action','Highest stage for target']):tx(a,x,22,s,6.35,ink,True)
   last=''
   for j,row in enumerate(d[d.drug_name.notna()].itertuples()):
    y=39+14.1*j;c=dict(FAP=teal,ITGAV=blue,MMP7=violet)[row.gene_symbol]
    if j%2==0:box(a,0,y-6.75,w,13.5,light)
    box(a,0,y-6.75,2.25,13.5,c)
    if last!=row.gene_symbol:tx(a,7,y,row.gene_symbol,6.4,c,True)
    last=row.gene_symbol
    name=row.drug_name if any(x.isdigit() for x in row.drug_name) else row.drug_name.capitalize()
    tx(a,71,y,name,6.18);tx(a,238,y,row.action_type.capitalize(),6.18)
    tx(a,362,y,row.target_max_clinical_stage.replace('_',' ').capitalize(),6.2)
   tx(a,0,h-7,'The supplied table has no named drug entries for TNFSF10, SELENOP or NPPB. Two doxycycline formulations are listed separately.',6.1,muted)
  else:
   for j,(g,l1,l2) in enumerate([('MMP7','The transplant-status association was nominal.', 'The drug entries do not establish renal benefit.'),('ITGAV','Circulating ITGAV and membrane integrin complexes','are distinct. These results do not establish drug toxicity.')]):
    x=j*258;box(a,x,18,245,55,[ice,mint][j]);tx(a,x+8,30,g,6.55,ink,True);tx(a,x+8,46,l1,6.25);tx(a,x+8,59,l2,6.25)
 figure('S3',[174,260,79],['Three evidence sources for targets with named compounds','Clinical-stage entries in the supplied Open Targets extract','Questions for functional follow-up'],p,'Genetic signals, kidney expression and drug annotations','a, Selected renal associations for the three proteins with named drug entries. Biopsy contrasts describe transcript abundance in GSE142025. Three-group q values are adjusted across 16 genes. Genetic estimates concern distinct phenotypes and circulating proteins. b, Fifteen named records for six screened targets, including separate formulations. Phase refers to the reported target-level maximum across indications in the supplied extract. It does not indicate development for kidney disease. c, Genetic and tissue associations alone cannot establish the benefit, harm or direction of a pharmacological intervention.','靶点、肾组织与药物注释对照')
if __name__=='__main__':
 for fn in [s2,s3]:
  if len(sys.argv)==1 or fn.__name__ in sys.argv:fn()
