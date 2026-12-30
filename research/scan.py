"""Empirical archival screens independent of ephemerides. Check S103 even when no dip."""
from pixels import *
from scipy.signal import find_peaks
def run():
 out=[];non=[]
 for s in SECTORS:
  f=SUR/f's{s}.fits'
  with fits.open(f)as h:
   if int(h[0].header['TICID'])!=352566383:raise ValueError(s)
   z=h[1].data;t=z.TIME.astype(float);y=z.SAP_FLUX.astype(float)
   m=np.isfinite(t+y)&(y>0)
   t,y,quality=t[m],y[m],z.QUALITY[m];exp=h[1].header['TIMEDEL']
  tg=np.arange(t[0]+.3,t[-1]-.3,1/72.)
  score=np.zeros(len(tg))
  for j,q in enumerate(tg):
   mw=[(np.abs(t-q-w)<(.04 if w==0 else .075))for w in [-.27,0.,.27]]
   if min(r.sum()for r in mw)<max(2,.035/exp):continue
   left,core,right=[np.median(y[mm]) for mm in mw]
   score[j]=1-2*core/(left+right)
  ix=find_peaks(score,height=.013,distance=32)[0];ix=ix[np.argsort(-score[ix])]
  for rank,i in enumerate(ix):
   sel=np.abs(t-tg[i])<.04
   out.append(dict(sector=s,rank=rank+1,btjd=tg[i],contrast=score[i],n=sel.sum(),flagged=(quality[sel]!=0).sum()))
  print(s,len(ix),[(round(tg[i].item(),3),round(score[i].item(),3))for i in ix[:6]])
  fn,t,img,x,y=cut(s)
  Y,X=np.indices(img.shape[1:]);d=np.hypot(X-x,Y-y)
  bg=np.median(img[:,d>1.65],axis=1)
  fl=(img[:,d<1.35]-bg[:,None]).sum(axis=1)
  for row in rows(OUT/'coverage.csv'):
   if s!=int(row['sector']) or s<94 or int(row['overlap']):continue
   mid=float(row['btjd']);off=abs(t-mid)
   o=(off>.16)&(off<.32);n=off<.059
   if o.sum()<30 or n.sum()<22:continue
   coeff=np.polyfit(t[o]-mid,fl[o],1)
   non.append(dict(sector=s,k=row['k'],linear=mid,n=n.sum(),fluxloss=1-np.median(fl[n]/np.polyval(coeff,t[n]-mid)),scatter=mad(fl[o]/np.polyval(coeff,t[o]-mid))))
 write('blind.csv',out);write('no_eclipse_pixels.csv',non)
if __name__=='__main__':run()
