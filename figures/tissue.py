from frame import *
from ukart import icon
def f5():
 d=get('kpmp_celltype');pt=get('kpmp_pt').set_index('Unnamed: 0')
 clusters=['POD','PEC','PT','DTL','ATL','TAL','DCT','CNT','PC','IC','PapE','EC','VSM/P','FIB','IMM','NEU']
 assert set(clusters)==set(d.subclass_l1) and set(genes)==set(d.gene_symbol)
 count=d.groupby('subclass_l1').n_nuclei.max()
 def p(a,i,w,h):
  if i==0:
   x=76+np.arange(16)*25.45; yy=68+15.15*np.arange(17)
   for l,r,t,c in [(0,1,'Glomerular',teal),(2,10,'Tubular and papillary',blue),(11,15,'Vascular, stromal and other',violet)]:
    mid(a,(x[l]+x[r])/2,23,t,6.4,c,True);line(a,x[l]-11,30,x[r]+11,30,c,1.2)
   tx(a,1,42,'Cell type',6.3,ink,True);tx(a,1,53,'Nuclei',6.15,muted)
   for j,n in enumerate(clusters):
    mid(a,x[j],42,n,6.15,ink,True);mid(a,x[j],53,f'{count[n]:,}',5.85,muted)
    if n=='PT':box(a,x[j]-12,60,24,258,ice)
   for j,g in enumerate(genes):
    y=yy[j];tx(a,1,y,g,6.25,ink)
    line(a,61,y+7.5,471,y+7.5,edge,.32)
    for u,r in enumerate(d[d.gene_symbol==g].set_index('subclass_l1').loc[clusters].itertuples()):
     if r.pct_expressed>0:dot(a,x[u],y,6.55*np.sqrt(r.pct_expressed/85),seq(np.sqrt(r.mean_expr/1.7)),ec='#397788',l=.22)
   tx(a,1,334,'Nuclei expressing gene',6.15,ink,True)
   for j,pct in enumerate([1,10,30,60,85]):
    dot(a,98+j*32,334,6.55*np.sqrt(pct/85),teal);mid(a,98+j*32,348,str(pct)+'%',6.1)
   tx(a,264,334,'Mean expression',6.15,ink,True);bar(a,337,331,156,seq,[(0,'0'),(np.sqrt(.1/1.7),'0.1'),(np.sqrt(.5/1.7),'0.5'),(np.sqrt(1/1.7),'1'),(1,'1.7')])
   tx(a,1,364,'The highlighted column marks the proximal tubule (PT). The RNA panel includes CKB in place of the NTproBNP assay.',6.1,muted)
  else:
   xx=72+25.45*np.arange(17)
   for j,g in enumerate(genes):tx(a,xx[j]-1,46,g,6.1,ink,False,'left',58)
   for k,cl in enumerate(pt.columns):
    y=55+k*14;tx(a,2,y,cl,6.3,ink,True)
    for j,g in enumerate(genes):
     col=pt.loc[g];r=col[cl]/col.max() if col.max()>0 else np.nan
     if np.isnan(r):heat(a,xx[j],y,25.45,14,0,missing=True)
     else:box(a,xx[j]-12.3,y-6.55,24.6,13.1,seq(r))
   tx(a,1,135,'Relative mean within each gene',6.3,ink,True)
   bar(a,118,132,100,seq,[(0,'0'),(.5,'0.5'),(1,'1')])
   tx(a,238,135,'Each column is divided by its largest substate mean.',6.1,muted)
   tx(a,238,146,'Read each gene across states, not against other genes.',6.1,muted)
 figure('F5',[372,155],['Transcript detection across 172,847 KPMP kidney nuclei','Proximal tubule expression across five substates'],p,'Cellular distribution of the kidney transcript panel','a, The Kidney Precision Medicine Project (KPMP) panel comprises 17 genes across 16 cell classes. Dot area is proportional to the percentage of nuclei with detectable expression. Colour shows mean expression on a square-root scale. The cell counts are descriptive and do not represent independent donors. b, Substate means divided by the maximum within each gene. Compare states within columns only. PT-S1 to PT-S3, proximal tubule segments. aPT and dPT are atlas substate labels. The RNA and protein panels differ.','肾脏单核表达与近端小管亚群')
def f6():
 d=get('kpmp_pseudo');d['q']=bh(d.pval_mwu)
 groups=['AKI','H-CKD','DKD']
 def p(a,i,w,h):
  if i<2:
   labs=['Ref','AKI','H-CKD','DKD'] if i==0 else groups
   x=80+np.arange(4)*46 if not i else 87+np.arange(3)*57
   tx(a,1,25,'Gene',6.3,ink,True)
   for j,z in enumerate(labs):
    mid(a,x[j],24,z,6.25,ink,True)
    mid(a,x[j],35,('n = '+str(dict(zip(['Ref']+groups,[13,6,4,6]))[z])) if not i else 'vs Ref',6.1,muted)
   for k,g in enumerate(genes):
    y=52+15.5*k
    tx(a,1,y,g,6.3)
    rows=d[d.gene_symbol==g].set_index('comparison').loc[[z+'_vs_Ref' for z in groups]]
    if not i:
     vals=np.r_[rows.mean_ref.iloc[0],rows.mean_case.values]
     vmax=d[['mean_ref','mean_case']].max().max()
     for j,v in enumerate(vals):
      t=(v/vmax)**.5
      box(a,x[j]-22.5,y-7.3,45,14.6,seq(t))
      mid(a,x[j],y,('<0.0001' if 0<v<.0001 else fmt(v,4)),5.95,white if t>.58 else ink)
    else:
     for j,r in enumerate(rows.itertuples()):
      sig=r.pval_mwu<.05
      heat(a,x[j],y,57,15.5,r.log2FC,2.4)
      mid(a,x[j],y,fmt(r.log2FC,2),6.15,white if abs(r.log2FC)>1.3 else ink,sig)
      if sig:box(a,x[j]-28,y-7.3,56,14.6,'none',ink,.85)
   if not i:
    tx(a,1,323,'Group mean',6.15,ink,True)
    bar(a,61,320,153,seq,[(0,'0'),(.5,fmt(vmax*.25,2)),(1,fmt(vmax,2))])
    tx(a,1,351,'Square-root colour scale. Values are untransformed means.',6.1,muted)
   else:
    tx(a,1,323,'log2 fold change',6.15,ink,True)
    bar(a,66,320,156,div,[(0,'−2.4'),(.5,'0'),(1,'2.4')])
    box(a,2,347,13,8,'none',ink,.8);tx(a,22,351,'Nominal P < 0.05, two-sided Mann–Whitney test',6.1,muted)
  else:
   icon(a,'nucleus',30,52,49)
   tx(a,63,27,'29 donors',7,teal,True);tx(a,63,42,'Reference group, 13 donors',6.3)
   tx(a,63,55,'Three disease groups, 16 donors',6.3)
   tx(a,63,68,'51 comparisons with reference',6.3)
   line(a,186,19,186,86)
   for j,(x,s) in enumerate(zip([201,261,365,490],['Group','Donors','Nominal P < 0.05','BH q < 0.05'])):
    (tx if not j else rt)(a,x,24,s,6.25,ink,True)
   for j,g in enumerate(groups):
    sel=d[d.comparison==g+'_vs_Ref'];y=40+16*j
    if j!=1:box(a,198,y-7,300,14)
    tx(a,201,y,g,6.3,ink,True)
    for x,n in zip([261,365,490],[int(sel.n_donors_case.iloc[0]),sum(sel.pval_mwu<.05),sum(sel.q<.05)]):rt(a,x,y,n,6.3)
   tx(a,0,98,f'The smallest Benjamini–Hochberg q value was {d.q.min():.3f} across all 51 comparisons. Donors are the units of inference.',6.2,muted)
 figure('F6',[361,106],['Mean donor-level expression','Change from the reference group','Donor counts and evidence after multiple testing'],p,'Kidney transcript differences across donor groups','a, Mean pseudobulk expression among reference donors (Ref), donors with acute kidney injury (AKI), hypertensive chronic kidney disease (H-CKD) or diabetic kidney disease (DKD). b, Log2 ratio of disease to reference means after adding 0.0001 to each mean. Outlines mark unadjusted two-sided Mann–Whitney P < 0.05. c, Additional sensitivity analysis applying Benjamini–Hochberg (BH) correction to the 51 supplied P values. None of the nominal differences survived this correction.','供者层面表达与多重检验',[2,1])
def f7():
 vals=pd.read_csv('data/biopsy_values.csv');stats=get('geo_gse').set_index('gene_symbol')
 gs=['MMP7','FAP','ITGAV','TNFSF10','HAVCR1','ITGAM']
 groups=['Control','Early_DN','Advanced_DN'];cs=[neutral,teal,rust]
 def p(a,i,w,h):
  if i<6:
   g=gs[i];t=stats.loc[g];rt(a,w-1,5,'Three-group q = '+pv(t.fdr_kruskal),6.25,muted)
   ymin=np.floor(vals[g].min());ymax=np.ceil(vals[g].max())
   step=max(1,int(np.ceil((ymax-ymin)/4)));ticks=np.arange(ymin,ymax+step,step)
   fy=lambda v:105-76*(v-ymin)/(ticks[-1]-ymin)
   tx(a,0,17,'log2 normalised read count',6,muted)
   for val in ticks:
    y=fy(val);rt(a,12,y,f'{val:g}',5.8);line(a,16,y,w-1,y)
   for k,grp in enumerate(groups):
    x=37+47*k;v=np.sort(vals.loc[vals.group==grp,g].values)
    l,md,u=np.percentile(v,[25,50,75]);iqr=u-l
    lo=min(v[v>=l-1.5*iqr]);hi=max(v[v<=u+1.5*iqr])
    line(a,x,fy(lo),x,fy(hi),cs[k],.85)
    for k0 in [lo,hi]:line(a,x-5,fy(k0),x+5,fy(k0),cs[k],.75)
    box(a,x-11,fy(u),22,fy(l)-fy(u),[light,mint,sand][k],cs[k],.75,z=4)
    line(a,x-11,fy(md),x+11,fy(md),ink,1.15,z=7)
    for jj,vv in enumerate(v):
     dot(a,x+(((jj*7)%11)-5)*1.55,fy(vv),1.66,cs[k],white,.34)
    mid(a,x,118,['Control','Early DN','Advanced DN'][k],5.9)
    mid(a,x,129,'n = '+str(len(v)),6.05,muted)
  else:
   tx(a,0,22,'Change in the mean log2 normalised count relative to controls',6.25,muted)
   dot(a,337,22,2.2,teal);tx(a,344,22,'Early DN',6.15);dot(a,414,22,2.2,rust,k='D');tx(a,421,22,'Advanced DN',6.15)
   for k in range(2):
    x=k*260;tx(a,x+1,39,'Gene',6.25,ink,True);rt(a,x+238,39,'BH q',6.15,ink,True)
    lo=np.r_[stats.diff_Adv_vs_Normal,stats.mean_Early_DN-stats.mean_Normal]
    ticks=np.arange(min(-1,math.floor(min(lo))),max(1,math.ceil(max(lo)))+1)
    f=scale(a,x+60,40,126,121,ticks)
    for j in range(8):
     ix=8*k+j;r=stats.iloc[ix];y=49+14.65*j
     tx(a,x+1,y,stats.index[ix],6.2,ink,r.fdr_kruskal<.05)
     dot(a,f(r.mean_Early_DN-r.mean_Normal),y-2.25,2,teal)
     dot(a,f(r.diff_Adv_vs_Normal),y+2.25,2,rust,k='D')
     rt(a,x+238,y,pv(r.fdr_kruskal),6.1,teal if r.fdr_kruskal<.05 else muted,r.fdr_kruskal<.05)
   tx(a,0,h-7,'The q values compare all three groups. They do not test a linear trend or either individual contrast.',6.2,muted)
 figure('F7',[137,137,193],gs+['Group contrasts for all 16 measured transcripts in GSE142025'],p,'Transcript abundance in human kidney biopsies','a–f, Each point is one biopsy in GSE142025. The groups comprise 9 controls, 6 early and 21 advanced diabetic nephropathy (DN) samples. The line shows the median, the box the interquartile range (IQR) and whiskers the most extreme observations within 1.5 IQR of the box. Horizontal offsets separate observations. Vertical scales vary by gene. g, Mean differences for each DN group versus control. Benjamini–Hochberg (BH) q values correspond to three-group Kruskal–Wallis tests across 16 genes. Thirteen met q < 0.05. These cross-sectional contrasts do not establish temporal progression.','肾活检样本分布及全基因对照',[3,3,1])
if __name__=='__main__':
 for fun in [f5,f6,f7]:
  if fun is f7 and not Path('data/biopsy_values.csv').exists():
   print('F7 needs the original GEO files. See README.md for local extraction.')
   continue
  if len(sys.argv)==1 or fun.__name__ in sys.argv:fun()
