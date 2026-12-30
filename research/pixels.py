"""TESS archival events, including quality-excluded S94. Do not discard competing signals."""
from predict import *
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import minimize_scalar
import zipfile
from scipy.interpolate import interp1d
EVENTS=[(94,3868.26055,'C_A94',.18),(101,4108.93968,'C_B101',.104),(101,4110.43863,'C_A101',.145),(102,4140.63079,'A_C102',.235)]
def template(mid):
 v=solution();d=np.arange(-.52,.521,.001);y,k=assigned(v,state(v[:16],mid+d))
 return interp1d(d,y/y.max(),bounds_error=False,fill_value=0.),y.max()
def fit_event(dt,y,tpl,width,deg,drift=True):
 m=np.isfinite(y+dt)&(abs(dt)<width+.19);t=dt[m];f=y[m];f=f/np.median(f[np.abs(t)>width+.01])
 A=np.vander(t,deg+1,increasing=True)
 def solve(tau,ret=False):
  w=tpl(t-tau)
  B=np.c_[A,-w]
  p=np.linalg.lstsq(B,f,rcond=None)[0]
  res=B@p-f
  if ret:return p,res
  return np.sum(res**2)
 tau=minimize_scalar(solve,method='bounded',bounds=(-.04,.04)).x if drift else 0.
 p,res=solve(tau,True)
 return p[-1]/p[0],tau,mad(res),p
def lightcurves():
 out=[];dat=[];controls=[];quality=[]
 for sec,mid,label,width in EVENTS:
  tpl,ymax=template(mid)
  d=fits.getdata(SUR/f's{sec}.fits',1);q=fits.getdata(SUR/f'field{sec}.fits',1)
  tau=d.TIME-mid;cen=abs(tau)<width
  for selection in ['all','good']:
   mask=(abs(tau)<width+.19)&np.isfinite(d.SAP_FLUX)
   if selection=='good':mask&=d.QUALITY==0
   r=dict(event=label,selection=selection,n_fit=int(mask.sum()),n_core=int((mask&cen).sum()),btjd='',depth='',scatter='')
   if mask.any():
    depth,shift,scatter,_=fit_event(tau[mask],d.SAP_FLUX[mask],tpl,width,2)
    r.update(btjd=mid+shift,depth=depth,scatter=scatter)
   quality.append(r)
  qy=np.interp(d.TIME,q.TIME,q.SAP_FLUX.astype(float))
  for name,y in [('SAP',d.SAP_FLUX),('DET',d.DET_FLUX),('SYS_RM',d.SYS_RM_FLUX),('neighbor',qy),('ratio',d.SAP_FLUX/qy)]:
   for deg in [1,2,3]:
    H,t0,s,p=fit_event(tau,y,tpl,width,deg)
    out.append(dict(event=label,sector=sec,product=name,degree=deg,pred_btjd=mid,mid=mid+t0,offset_min=t0*1440,depth=H,expected=ymax,mad=s,count=cen.sum(),zero=(d.QUALITY[cen]==0).sum()))
    if name=='SAP' and deg==2:
     print(label,'nominal',mid,mid+t0,H,ymax,cen.sum(),(d.QUALITY[cen]==0).sum())
     base=np.median(y[(abs(tau)>width+.01)&(abs(tau)<width+.19)])
     for i in np.where(abs(tau)<width+.19)[0]:
      dat.append(dict(event=label,btjd=d.TIME[i],dt_h=tau[i]*24,quality=int(d.QUALITY[i]),SAP=y[i],background=d.SAP_BKG[i],DET=d.DET_FLUX[i],neighbor=qy[i],norm=y[i]/base/np.polynomial.polynomial.polyval(tau[i],p[:-1]),predicted=tpl(tau[i]).item()*ymax))
  if label=='C_B101':
   # Negative controls at fixed centres, not maximised over timing offset.
   for s in [94,101,102,103]:
    h=fits.getdata(SUR/f's{s}.fits',1)
    ok=(h.QUALITY==0)&np.isfinite(h.SAP_FLUX)
    t=h.TIME[ok];y=h.SAP_FLUX[ok]
    for t0 in np.arange(t[0]+.30,t[-1]-.30,.06):
     if any(abs(c-t0)<w+.31 for ss,c,nam,w in EVENTS if ss==s):continue
     m=abs(t-t0)<width+.19
     if m.sum()<214 or (abs(t-t0)<.05).sum()<35:continue
     h0,_,err,_=fit_event(t[m]-t0,y[m],tpl,width,2,False)
     controls.append(dict(sector=s,mid=t0,depth=h0,scatter=err))
   print('shallow',fit_event(tau,d.SAP_FLUX,tpl,width,2,False)[:2],'max control',max(q['depth'] for q in controls),len(controls))
 write('outer_methods.csv',out);write('outer_curves.csv',dat);write('time_controls.csv',controls)
 write('outer_quality.csv',quality)
def cut(sec):
 for fn in [f'pix{sec}.zip',f'compact{sec}.zip',f'small{sec}.zip',f'tiny{sec}.zip']:
  if not (SUR/fn).exists():continue
  with zipfile.ZipFile(SUR/fn)as fp:
   name=fp.namelist()[0]
   if f's{sec:04d}-' not in name:raise ValueError(name)
   with fits.open(io.BytesIO(fp.read(name)))as h:
    d=h[1].data;t=d.TIME.astype(float);img=d.FLUX.astype(float)
    m=np.isfinite(t)&(d.QUALITY==0)&np.isfinite(img).all(axis=(1,2))
    w=WCS(h[2].header)
    x,y=w.all_world2pix(RA,DEC,0)
    return fn,t[m],img[m],float(x),float(y)
 raise FileNotFoundError(sec)
def difference(sec,mid,label,width):
 fn,t,img,x,y=cut(sec)
 dt=t-mid;m=abs(dt)<width+.22;t=t[m];dt=dt[m];img=img[m]
 if (abs(dt)<width*.3).sum()<2:raise ValueError(label)
 Y,X=np.indices(img.shape[1:]);dist=np.hypot(X-x,Y-y)
 base=abs(dt)>width+.02
 med=np.median(img[base],axis=0)
 # Remove a common scattered-light time series from faint off-source pixels.
 candidates=med.copy();candidates[dist<1.32]=np.inf
 low=np.argsort(candidates.ravel())[:max(4,int(.24*med.size))]
 sky=np.median(img.reshape(len(t),-1)[:,low],axis=1)
 dcube=img-sky[:,None,None]
 tpl,ymax=template(mid);w=tpl(dt)
 A=np.c_[np.ones(len(t)),dt,dt**2,-w]
 z=np.linalg.lstsq(A,dcube.reshape(len(t),-1),rcond=None)[0]
 diff=z[-1].reshape(med.shape);baseline=z[0].reshape(med.shape)
 core=dist<1.65
 # No source position prior within the central support for the peak.
 yy,xx=np.unravel_index(np.argmax(diff),diff.shape)
 weight=np.where(dist<1.85,np.maximum(diff,0.),0.)
 cx=np.sum(weight*X)/weight.sum();cy=np.sum(weight*Y)/weight.sum()
 out=dict(event=label,sector=sec,product=fn,mid=mid,n=len(t),core_n=sum(w>.5),x=x,y=y,cx=cx,cy=cy,offset=np.hypot(cx-x,cy-y),peak_x=xx,peak_y=yy,peak_dist=dist[yy,xx],depth=np.sum(diff[core])/np.sum(baseline[core]),expected=ymax,sky_span=np.ptp(sky),corr='',amp_ratio='')
 print(label,np.round([out[k]for k in ['x','y','cx','cy','offset','peak_dist','depth','expected']],5))
 grid=[dict(event=label,x=a,y=b,signal=diff[b,a],bgsub=baseline[b,a],dist=dist[b,a]) for a,b in zip(X.ravel(),Y.ravel())]
 light=dcube[:,core].sum(axis=1)
 dat=[dict(event=label,dt_h=24*a,flux=b,sky=c,model=q*ymax)for a,b,c,q in zip(dt,light,sky,w)]
 return out,grid,dat,diff
def run():
 out=[];grid=[];lc=[];patch={}
 targets=[(13,1671.09446,'A_B13',.12),(27,2047.51312,'A_B27',.10),(67,3134.82833,'A_B67',.12)]+EVENTS
 for s,t,lab,width in targets:
  o,d,l,p=difference(s,t,lab,width)
  out.append(o);grid+=d;lc+=l;patch[lab]=p
 for o in out:
  if o['event']=='C_B101':
   s=patch['C_B101'].ravel();q=patch['C_A101'].ravel()
   o['corr']=np.corrcoef(s,q)[0,1];o['amp_ratio']=np.dot(s,q)/np.dot(q,q)
 write('pixels.csv',out);write('pixel_maps.csv',grid);write('pixel_flux.csv',lc)
if __name__=='__main__':
 lightcurves()
 if len(sys.argv)==1:run()
