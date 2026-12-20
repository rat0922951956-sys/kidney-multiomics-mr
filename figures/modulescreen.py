"""Complete screen of metabolite associations and indirect effects.

Claim: within the available tests only two of 31 indirect paths survive
separate BH adjustment, whereas no reverse estimate meets the threshold.
Quantitative grid: a contrasts direction-specific MR results, b locates
path-specific indirect effects, c quantifies selection under multiplicity.
The shared Python frame supplies the 183-mm vector, raster and panel exports.
"""
from frame import *

def s4():
    f,r,m=ft.copy(),rv.copy(),med.copy()
    f['Z']=f.beta_ivw_re/f.se_ivw_re
    r['Z']=r.rev_beta_ivw/r.rev_se_ivw
    m['Z']=m.beta_mediated/m.se_mediated
    r['q']=bh(r.rev_pval_ivw)
    m['q']=bh(m.pval_mediation)
    assert np.allclose(bh(f.pval_ivw_re),f.fdr_ivw,rtol=1e-8,atol=1e-15)
    sets=[(f.pval_ivw_re,f.fdr_ivw),(r.rev_pval_ivw,r.q),(m.pval_mediation,m.q)]
    assert all(np.isfinite(d.Z).all() and d.Z.abs().max()<=5.5 for d in [f,r,m])
    assert all(np.isfinite(p).all() and np.isfinite(q).all() for p,q in sets)
    assert [len(i) for i in [f,r,m]]==[80,20,31]
    f=f.set_index(['metabolite','outcome'],verify_integrity=True)
    r=r.set_index(['metabolite','reverse_exposure'],verify_integrity=True)
    m=m.set_index(['protein','mediator_metabolite','outcome'],verify_integrity=True)
    forward=[ends[i] for i in [0,1,2,3,4,6,11,12]]
    reverse=[ends[i] for i in [0,2]]
    paths=[(g,x) for g in ['TNFSF10','ITGAV','NPPB','ITGAM'] for x in mets if (g,x) in m.index]
    assert len(paths)==10 and set(m.index.get_level_values(2))==set(forward[:-1])
    heads=['eGFRcrea','eGFRcys','uACR','eGFR','CKD','DKD','AD /','WMH']
    tails=['','','','decline','','','dementia','volume']
    def name(a,x,y,j):
        if tails[j]:
            mid(a,x,y-4.1,heads[j],6.1)
            mid(a,x,y+4.1,tails[j],6.1)
        else:
            mid(a,x,y,heads[j],6.1)
    def key(a,y,missing=False):
        tx(a,1,y,'Signed Z',6.1,ink,True)
        bar(a,44,y-2.5,105,div,[(0,'−5.5'),(.5,'0'),(1,'5.5')])
        hkey(a,182,y)
        if missing:
            heat(a,367,y,16,11,0,missing=True)
            tx(a,380,y,'No reported estimate',6.15)
        else:
            tx(a,360,y,'BH correction by test family',6.05,muted)
    def draw(a,i,width,h):
        if i==0:
            dx=(width-74)/10
            xs=[66+(j+.5)*dx+(8 if j>=8 else 0) for j in range(10)]
            for l,u,t,c in [(0,7,'Forward MR from each metabolite to the indicated outcome',teal),(8,9,'Reverse MR',violet)]:
                mid(a,(xs[l]+xs[u])/2,21,t,6.45,c,True)
                line(a,xs[l]-dx/2,28,xs[u]+dx/2,28,c,1.1)
            tx(a,1,41,'Metabolite',6.35,ink,True)
            for j,x in enumerate(xs):name(a,x,40,j if j<8 else (j-8)*2)
            for k,g in enumerate(mets):
                y=58+k*12.75
                tx(a,1,y,g,6.25,ink,g.startswith('VLDL'))
                for j,o in enumerate(forward+reverse):
                    row=(f if j<8 else r).loc[(g,o)]
                    p,q=(row.pval_ivw_re,row.fdr_ivw) if j<8 else (row.rev_pval_ivw,row.q)
                    heat(a,xs[j],y,dx,12.75,row.Z,5.5,2 if q<.05 else int(p<.05))
            key(a,190)
        elif i==1:
            dx=(width-125)/7
            tx(a,1,28,'Protein',6.3,ink,True)
            tx(a,54,28,'Mediator',6.3,ink,True)
            for j in range(7):name(a,125+dx*(j+.5),28,j)
            for k,(g,t) in enumerate(paths):
                y=47+k*13
                if k==0 or g!=paths[k-1][0]:
                    tx(a,1,y,g,6.35,ink,True)
                    if k:line(a,1,y-6.5,width,y-6.5,neutral,.45)
                tx(a,54,y,t,6.3)
                for j,o in enumerate(forward[:-1]):
                    x=125+dx*(j+.5)
                    if (g,t,o) not in m.index:heat(a,x,y,dx,13,0,missing=True)
                    else:
                        row=m.loc[(g,t,o)]
                        heat(a,x,y,dx,13,row.Z,5.5,2 if row.q<.05 else int(row.pval_mediation<.05))
            key(a,182,True)
        else:
            cols=[2,151,245,337,455]
            for j,t in enumerate(['Test family','Tests','Nominal P < 0.05','FDR < 0.05','Minimum FDR']):
                (tx if not j else mid)(a,cols[j],22,t,6.25,ink,True)
            for k,((p,q),name0) in enumerate(zip(sets,['Forward MR','Reverse MR','Indirect effects'])):
                y=38+k*15.5
                box(a,0,y-7,width,14,[mint,'#F2EDF5',ice][k])
                tx(a,2,y,name0,6.35,ink,True)
                for x,t in zip(cols[1:],[len(p),sum(p<.05),sum(q<.05),pv(min(q))]):
                    mid(a,x,y,t,6.4,ink,True)
            tx(a,1,87,'Nominal counts include all FDR-supported estimates. Only the two TNFSF10–VLDL paths to uACR met the indirect-effect threshold.',6.2,muted)
            tx(a,1,99,'The reverse and indirect-effect adjustments are additional sensitivity analyses of the reported tests.',6.2,muted)
    figure('S4',[206,197,105],
           ['Metabolites as exposures and as outcomes','Indirect effects of circulating proteins through candidate metabolites','Associations before and after adjustment for multiple testing'],
           draw,'Metabolite associations and indirect effects across all reported tests',
           'a, Forward Mendelian randomisation (MR) treats the metabolite as exposure. Reverse MR treats the indicated kidney trait as exposure. Colours show signed inverse-variance weighted coefficients divided by their standard errors. b, Indirect effects are products of two coefficients divided by their Sobel standard errors for display as Z scores. Grey slashes mark combinations absent from the reported mediation table. Diamonds denote a Benjamini–Hochberg (BH) false discovery rate (FDR) below 0.05. Open circles denote two-sided nominal P < 0.05 only. c, BH adjustment used separate families of 80 forward, 20 reverse and 31 indirect-effect tests. The latter two adjustments were calculated for this sensitivity analysis. The absence of FDR-supported reverse estimates does not establish a one-way mechanism. AD, Alzheimer disease. WMH, white matter hyperintensity. CKD, chronic kidney disease. DKD, diabetic kidney disease. eGFR, estimated glomerular filtration rate. uACR, urinary albumin-to-creatinine ratio. VLDL, very-low-density lipoprotein.',
           '代谢物双向关联与间接效应的多重检验核对')

if __name__=='__main__':
    s4()
