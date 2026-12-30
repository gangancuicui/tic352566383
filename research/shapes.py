"""Joint shape extraction allowing separate dilutions, speeds and impact parameters."""
from light import *
S=[13,27,67]
def fit(u=.42,v=.18,f=.95,method='SAP_FLUX',tag='base',degree=1):
 events=[r for r in rows(OUT/'tess_events.csv') if r['type']=='inner']
 data=[]
 for r in events:
  sec=int(r['sector'])
  dt,y,exp,sig=measured(sec,float(r['tc']),method,.39,degree)
  x,w=np.polynomial.legendre.leggauss(11)
  data.append((S.index(sec),dt,dt[:,None]+x*exp/2,y,sig,np.vander(dt,degree+1,True)))
 def fun(z,full=False):
  k=z[0]; mul=z[1:4];speed=z[4:7];bs=z[7:10];ds=z[10:13];tc=z[13:]
  a=[];d=[];b=[]
  for j,(i,t,x,y,sig,A) in enumerate(data):
   B=bs[i]+ds[i]*([j-1.5,j-5,j-8.5][i])
   loss=mul[i]*f*occult(np.hypot(B,(x-tc[j])*speed[i]),k,u,v)@(w/2)
   D=A*(1-loss[:,None])
   co=np.linalg.lstsq(D,y,rcond=None)[0]
   a.append((y-D@co)/sig)
   b.append((y/(A@co),loss))
   d.append(B)
  a.extend([(mul-1)/.075,ds/.012])
  if full:return a,b,d
  return np.concatenate(a)
 z0=np.r_[.31, .96,1.,1.,13.,13.,13.,.29,1.05,.39,0.,0.,0.,np.zeros(11)]
 lo=np.r_[.19,[.65]*3,[8.]*3,[.025]*3,[-.035]*3,[-.035]*11]
 hi=np.r_[.51,[1.32]*3,[21.]*3,[1.25]*3,[.035]*3,[.035]*11]
 fit=least_squares(fun,z0,bounds=(lo,hi),x_scale='jac',loss='soft_l1',f_scale=2.5,ftol=2e-7,max_nfev=130)
 if not fit.success:raise ValueError(fit.message)
 z=fit.x;err=np.sqrt(np.diag(np.linalg.inv(fit.jac.T@fit.jac)))
 a,b,d=fun(z,True)
 print(tag,np.round(z[:13],5),np.round(err[:13],5),round(fit.cost,2),flush=True)
 out=[]; prof=[]; secd=[]
 for j,r in enumerate(events):
  i,t,x,y,sig,A=data[j];B=d[j];sp=z[4+i];k=z[0]
  t1=float(r['tc'])+z[13+j]
  dur=48*np.sqrt((1+k)**2-B*B)/sp
  rec=dict(k=int(r['cycle']),sector=S[i],tc=t1,err_min=err[13+j]*1440,b=B,speed=sp,depth=f*z[1+i]*occult(B,k,u,v),dur_h=dur,scale=z[1+i],radius_ratio=k,rms=rms(a[j])*sig)
  out.append(rec)
  prof.extend(dict(k=rec['k'],dt_h=24*dt,y=yy,model=1-ll)for dt,yy,ll in zip(t-z[13+j],*b[j]))
  if tag=='base':
   ts=t1+3.45
   dt,fl,ex,noise=measured(S[i],ts,'SAP_FLUX',.35)
   xx,wt=np.polynomial.legendre.leggauss(9)
   X=dt[:,None]+ex*xx/2
   def secondary(p,store=False):
    o,h=p
    amp=h*dip((X-o)/k,B/k,sp,1/k,1.,.5,.15)@(wt/2)
    M=np.c_[np.ones(len(fl)),dt]*(1-amp[:,None])
    par=np.linalg.lstsq(M,fl,rcond=None)[0]
    return (fl-M@par)/noise
   sol=least_squares(secondary,[0,.006],bounds=([-.075,0.],[.075,.025]),loss='soft_l1')
   er=np.sqrt(np.diag(np.linalg.pinv(sol.jac.T@sol.jac)))
   secd.append(dict(k=rec['k'],sector=S[i],tc=ts+sol.x[0],err_min=er[0]*1440,light=sol.x[1],light_err=er[1],n=len(fl),snr=sol.x[1]/max(er[1],1e-8)))
 if tag=='base':
  write('inner.csv',out);write('profiles.csv',prof);write('secondary.csv',secd)
  for r,a in zip(out,secd):print(r['k'],np.round([r['tc'],r['err_min'],r['b'],r['dur_h'],a['tc'],a['err_min'],a['light'],a['snr']],5))
 return dict(tag=tag,u=u,v=v,lightA=f,method=method,degree=degree,cost=fit.cost,**{name:zz for name,zz in zip('k c13 c27 c67 v13 v27 v67 b13 b27 b67 d13 d27 d67'.split(),z)},**{'t'+str(r['k']):r['tc'] for r in out})
if __name__=='__main__':
 opts=[('base',{}),('hot',dict(u=.30,v=.2)),('cool',dict(u=.55,v=.15)),('third0',dict(f=.994)),('third10',dict(f=.89)),('det',dict(method='det')),('curved',dict(degree=2))]
 import sys
 out=[fit(tag=tag,**kw)for tag,kw in opts if len(sys.argv)==1 or tag=='base']
 if len(out)>1:write('shape_tests.csv',out)
