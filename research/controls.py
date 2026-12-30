"""Spatial-template controls, independent timing shifts, and local sector deletions."""
from pixels import *
def controls():
 ref=difference(101,4110.43863,'C_A101',.145)[3].ravel()
 fn,t,img,X,Y=cut(101)
 y,x=np.indices(img.shape[1:]);A=np.c_[x.ravel()*0+1,x.ravel(),y.ravel()]
 wob=ref-A@np.linalg.lstsq(A,ref,rcond=None)[0]
 flux=img.reshape(len(t),-1)@wob/(wob@wob)
 tpl,peak=template(4108.93968)
 allc=rows(OUT/'time_controls.csv');cand=[q for q in allc if q['sector']=='101']
 mids=[4108.93968]+[float(q['mid'])for q in cand]
 rows0=[]
 for j,mid in enumerate(mids):
  m=abs(t-mid)<.324
  dt=t[m]-mid;w=tpl(dt)
  mat=np.c_[np.ones(len(dt)),dt,dt**2,-w]
  p=np.linalg.lstsq(mat,img[m].reshape(len(dt),-1),rcond=None)[0]
  diff=p[-1];clean=diff-A@np.linalg.lstsq(A,diff,rcond=None)[0]
  k=clean@wob/(wob@wob)
  grad=np.linalg.norm(diff-clean)
  raw=np.linalg.lstsq(mat,flux[m],rcond=None)[0]
  if abs(k-raw[-1])>1e-7:raise ValueError('spatial and temporal projections')
  rows0.append(dict(role='signal' if j==0 else 'control',btjd=mid,n=m.sum(),sap=fit_event(*sapdata(mid),tpl,.104,2,False)[0] if j==0 else cand[j-1]['depth'],scale=k,correlation=clean@wob/np.linalg.norm(clean)/np.linalg.norm(wob),depth=.1458855947*k,gradient=grad))
 write('spatial_controls.csv',rows0)
 print('spatial',rows0[0],max(rows0[1:],key=lambda r:r['scale']),max(rows0[1:],key=lambda r:float(r['sap'])),len(rows0))
 # Check equivalent time shifts on fixed ASAS-SN times with all visits retained.
 a=[r for r in rows(OUT/'visits.csv') if r['source']=='AS' and r['kind'] not in ('BonA','AonB')]
 y=col(a,'loss');tt=col(a,'btjd');v=solution()
 hist=[q for q in rows(OUT/'outer_history.csv') if q['kind']=='ConA' and float(q['depth'])>0]
 time=col(hist,'btjd');off=np.arange(-.5,.501,.002)
 r=state(v[:16],(time[:,None]+off).ravel());depth=losses(v,r)['ConA'].reshape(len(time),-1)
 def score(dt):
  t0=tt-dt
  j=np.searchsorted((time[1:]+time[:-1])/2,t0)
  dx=t0-time[j];test=abs(dx)<.49
  idx=j[test];ix=np.rint((dx[test]+.5)/.002).astype(int)
  dep=depth[idx,ix];delta=y[test]**2-(y[test]-dep)**2
  return dict(dt=dt,gain=delta.sum(),visits=sum(dep>.02),events=len(set(idx[dep>.02])),deep_matches=sum((y[test]>.04)&(dep>.04)))
 z=[score(0.)]+[score(i)for i in np.r_[np.arange(-40.,-.39,.04),np.arange(.4,40.01,.04)]]
 print('AS shift',z[0],max(z[1:],key=lambda p:p['gain']),len(z));write('time_shifts.csv',z)
def sapdata(mid):
 d=fits.getdata(SUR/'s101.fits',1)
 good=d.QUALITY==0
 return d.TIME[good]-mid,d.SAP_FLUX[good]
def holdout():
 out=[]
 for s in [13,27,67,101,102]:
  r=read('photo_omit'+str(s)+'.json')
  v=np.array(r['v']);x=v[:16]
  a=[z for z in rows(OUT/'tess_events.csv') if int(z['sector'])==s]
  tt=col(a,'tc');st=state(x,tt)
  dt,b,speed,z=impact(st,x,1 if s<100 else 2)
  ev=assigned(v,st)[0]
  for i,q in enumerate(a):
   out.append(dict(omitted=s,success=r['success'],tc=tt[i],offset_min=dt[i]*1440,impact=b[i],loss_at_tc=ev[i],depth=q['depth'],mutual=mutual(x)))
 write('omitted.csv',out)
if __name__=='__main__':controls();holdout()
