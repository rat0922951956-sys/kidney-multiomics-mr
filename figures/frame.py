"""Common scale, labels and print dimensions for human kidney multi-omics."""
from pathlib import Path
import os,sys,json,string,subprocess,math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
import matplotlib.patches as pa
import matplotlib.colors as mc
from matplotlib.transforms import Bbox
try:
 from audit_panel_alignment import require_matplotlib_panel_alignment
except ModuleNotFoundError:
 require_matplotlib_panel_alignment = None
mpl.rcParams.update({'font.family':'Arial','font.size':6.4,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.unicode_minus':True,'lines.solid_capstyle':'round','svg.hashsalt':'kidney-atlas'})
for d in ['qa','fig','panels','books']:Path(d).mkdir(exist_ok=True)
PREVIEW=int(os.environ.get('SCREEN_PROOF_RESOLUTION','144'))
W=183/25.4*72
w=W-14
ink='#172F43'; muted='#435B6B'; blue='#285C90';teal='#007C76';rust='#BD4A31';violet='#745583';gold='#B58030';white='#FFFFFF';edge='#CCDADE';light='#EFF4F5';mint='#E0F1EC';ice='#E5EFF8';sand='#FBF0E4';neutral='#758996'
div=mc.LinearSegmentedColormap.from_list('effect',[blue,'#76B1CA','#F6F7F5','#E7A383','#B33629'])
seq=mc.LinearSegmentedColormap.from_list('expression',['#EBF6F6','#84C7C2','#218981','#174364'])
def get(key):return pd.read_csv(next(Path('../results/tables').glob(key+'*.csv')))
mr=get('master_mr')
ft=get('nmr_10metabolites_forward')
rv=get('nmr_10metabolites_reverse')
med=get('two_step')
domains=['CKDGen','FinnGen','Brain and heart']
proteins='FAP ITGAV TNFSF10 MMP7 SELENOP NPPB NTproBNP WFIKKN1 HAVCR1 ITGAM HRC PTPRF ITGA11 MEP1B CDA ADGRE2 SKAP1'.split()
genes=[x for x in proteins if x!='NTproBNP'];genes.insert(12,'CKB')
ends=['CKDGen_eGFRcrea','CKDGen_eGFRcys','CKDGen_uACR','CKDGen_eGFR_decline_adjDM','FinnGen_CKD','FinnGen_AKI','FinnGen_DKD','FinnGen_Glomerular','FinnGen_IgAN','FinnGen_Dialysis','FinnGen_Transplant','Bellenguez_AD_Dementia','BIG40_WMH_Volume','BIG40_Left_Hippocampus','BIG40_Right_Hippocampus','HERMES_Heart_Failure']
outnames=['eGFRcrea','eGFRcys','uACR','eGFR decline','CKD','AKI','DKD','Glomerular','IgAN','Dialysis','Transplant','AD / dementia','WMH volume','L. hippocampus','R. hippocampus','Heart failure']
label=dict(zip(ends,outnames))
mets=['Albumin','VLDL.L','VLDL.size','Total.FA','Total.L','Total.C','Clinical.LDL.C','non.HDL.C','PUFA','Glucose']
assert len(mr)==254 and set(mr.outcome)==set(ends) and set(mr.exposure)==set(proteins)
def tx(ax,x,y,s,size=6.3,c=ink,b=False,j='left',rot=0):
 return ax.text(x,y,str(s),ha=j,va='center',fontsize=size,fontweight='bold' if b else 'normal',color=c,rotation=rot,rotation_mode='anchor',clip_on=False,zorder=21)
def mid(ax,x,y,s,size=6.3,c=ink,b=False):return tx(ax,x,y,s,size,c,b,'center')
def rt(ax,x,y,s,size=6.3,c=ink,b=False):return tx(ax,x,y,s,size,c,b,'right')
def line(ax,x,y,X,Y,c=edge,l=.45,ls='-',z=3):
 ax.plot([x,X],[y,Y],lw=l,color=c,ls=ls,zorder=z,clip_on=False)
def box(ax,x,y,width,height,c=light,ec='none',l=.45,z=1):
 ax.add_patch(pa.Rectangle((x,y),width,height,facecolor=c,edgecolor=ec,lw=l,clip_on=False,zorder=z))
def dot(ax,x,y,r=2.35,c=teal,ec='none',l=.5,k='o'):
 ax.plot(x,y,marker=k,ms=r*2,markerfacecolor=c,mec=ec,mew=l,ls='none',clip_on=False,zorder=9)
def arrow(ax,x,y,X,Y,c=teal,ls='-',l=.94):
 ax.add_patch(pa.FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',linewidth=l,color=c,mutation_scale=7,linestyle=ls,shrinkA=0,shrinkB=0,clip_on=False,zorder=4))
def pv(p):
 if not np.isfinite(p):return 'NA'
 if p<.001:return ('%.2g'%p).replace('e-0','e-')
 return ('%.3f'%p)
def fmt(x,n=3):return f'{x:.{n}f}'.replace('-','−')
def bh(p):
 p=np.asarray(p); ix=np.argsort(p);out=np.zeros(len(p))
 out[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]);return out
def scale(ax,x,y,W,H,ticks,log=False,lim=None,fs=6):
 a,b=lim or (min(ticks),max(ticks))
 def fx(t):return x+W*(np.log(t/a)/np.log(b/a) if log else (t-a)/(b-a))
 for t in ticks:
  iszero=t==(1 if log else 0)
  line(ax,fx(t),y,fx(t),y+H,neutral if iszero else edge,.64 if iszero else .37,'--' if iszero else '-')
  mid(ax,fx(t),y+H+8,f'{t:g}'.replace('-','−'),fs)
 line(ax,x,y+H,x+W,y+H,muted,.48)
 return fx
def ci(ax,f,y,lo,val,hi,c=teal,r=2.2,k='o'):
 line(ax,f(lo),y,f(hi),y,c,1.02)
 dot(ax,f(val),y,r,c,k=k)
def bar(ax,x,y,L,cmap,ticks,fs=5.9):
 for j in range(110):box(ax,x+L*j/110,y,L/110+.1,5,cmap(j/109))
 for f,t in ticks:mid(ax,x+L*f,y+13,t,fs)
def zcolor(z,m=4):return div(np.clip(.5+.5*z/m,0,1))
def heat(ax,x,y,dx,dy,z,cut=4,sig=0,missing=False):
 if missing:
  box(ax,x-dx/2+.45,y-dy/2+.45,dx-.9,dy-.9,'#E3E6E8')
  line(ax,x-2.5,y+2.5,x+2.5,y-2.5,neutral,.65);return
 box(ax,x-dx/2+.43,y-dy/2+.43,dx-.86,dy-.86,zcolor(z,cut))
 if sig:
  c=white if abs(z)>.58*cut else ink
  dot(ax,x,y,2.3,c if sig==2 else 'none',c,.7,'D' if sig==2 else 'o')
def hkey(ax,x,y):
 dot(ax,x,y,2.15,ink,k='D');tx(ax,x+6,y,'FDR < 0.05',6.1)
 dot(ax,x+63,y,2.15,'none',ink,.7);tx(ax,x+69,y,'Nominal P < 0.05 only',6.1)
def figure(key,hs,titles,fn,title,caption,cn,cols=None):
 # One GridSpec. All positions and spaces are physical print points.
 gap=14;H=sum(hs)+(len(hs)-1)*gap+14
 fig=plt.figure(figsize=(W/72,H/72),dpi=PREVIEW,facecolor=white)
 ncol=1 if cols is None else max(cols)
 gs=fig.add_gridspec(len(hs),ncol,left=7/W,right=1-7/W,top=1-7/H,bottom=7/H,height_ratios=hs,hspace=gap/np.mean(hs),wspace=gap/((w-gap*(ncol-1))/ncol))
 panels=[]
 for row,h in enumerate(hs):
  n=1 if cols is None else cols[row]
  for j in range(n):
   i=len(panels);a=fig.add_subplot(gs[row,j*ncol//n:(j+1)*ncol//n]);width=(w-(n-1)*gap)/n
   a.set_xlim(0,width);a.set_ylim(h,0);a.set_axis_off()
   tx(a,0,5,string.ascii_lowercase[i],8.4,ink,True)
   tx(a,12,5,titles[i],7,ink,True)
   fn(a,i,width,h);panels.append(a)
 fig.canvas.draw()
 if require_matplotlib_panel_alignment is not None:
  require_matplotlib_panel_alignment(fig,axes=panels,panel_ids=list(string.ascii_lowercase[:len(panels)]),json_out=f'qa/{key}.alignment.json',require_panel_labels=True,strict=True)
 meta=dict(title=title,legend=caption,cn=cn,panels=titles,H=H)
 Path('qa/'+key+'.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
 if '--panels' not in sys.argv:
  fig.savefig('qa/'+key+'.png',dpi=PREVIEW)
  path='fig/'+key
  fig.savefig(path+'.pdf')
  fig.savefig(path+'.svg')
  if '--draft' not in sys.argv:
   fig.savefig(path+'.png',dpi=600)
   fig.savefig(path+'.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 print(key,'export',flush=True)
 if '--draft' not in sys.argv:
  for j,a in enumerate(panels):
   for other in panels: other.set_visible(other is a)
   r=a.get_position();bb=Bbox.from_extents(r.x0*W-5,r.y0*H-5,r.x1*W+5,r.y1*H+5).transformed(mpl.transforms.Affine2D().scale(1/72))
   for ext in ['svg','pdf','png']:
    fig.savefig('panels/'+key+'_'+string.ascii_lowercase[j]+'.'+ext,bbox_inches=bb,dpi=600)
 plt.close(fig)
