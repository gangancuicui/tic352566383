"""Local photodynamical solution. Fluxes replace, rather than duplicate, event summaries."""
from solve import *
from light import occult,measured
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import least_squares
ALL=NAMES+'RB_RA RC_RA fB fC'.split()
SCALE=np.r_[STEP,.016,.03,.001,.005]
LOW=np.r_[LO,.20,.27,.001,.01]
HIGH=np.r_[HI,.42,.74,.022,.095]
@lru_cache
def phot():
 a,b,al,rv,no=inputs()
 out=[]
 for j,r in enumerate(a+b+rows(OUT/'tess_events.csv')[-2:]):
  s=int(r['sector']);tc=float(r['tc'])
  dt,y,exp,sig=measured(s,tc,'SAP_FLUX',.45,1,j==23)
  mask=abs(dt)>(.235 if j==23 else .15)
  base=np.polyfit(dt[mask],y[mask],1)
  y=y/np.polyval(base,dt)
  group=np.rint(dt/max(exp,.008)).astype(int)
  for k in np.unique(group):
   m=group==k
   dur=(dt[m].max()-dt[m].min())+exp
   ctr=np.mean(dt[m])
   if abs(ctr)>(.235 if j==23 else .14):continue
   # Noise floor covers variability on timescales of one bin and the local baseline.
   se=np.hypot(sig/np.sqrt(m.sum()),.0015 if j<11 or s==101 else .00092)
   out.append((j,s,tc,ctr,dur,1-y[m].mean(),se))
 z=np.array(out).T
 return z[0].astype(int),z[1].astype(int),*z[2:]
def acc(r,x):
 p=r[:,:,:3]
 m=x[13]/(1+x[14])*np.array([1.,x[14],x[4]*(1+x[14])])
 a=np.zeros_like(p)
 for i,k in [(0,1),(0,2),(1,2)]:
  d=p[:,k]-p[:,i];f=G*d/np.linalg.norm(d,axis=1)[:,None]**3
  a[:,i]+=f*m[k];a[:,k]-=f*m[i]
 return a
X,WQ=np.polynomial.legendre.leggauss(5)
def model(v,r,ld,sky=None):
 x=v[:16];kb,kc,fb,fc=v[16:];p=apparent(r)
 j,s,t,dt,e,y,sig=phot()
 d=dt[:,None]+e[:,None]*X/2
 if sky is None:
  a=acc(r,x);tgt=np.where(np.arange(len(r))<22,1,2)
  def rel(arr):return (arr[np.arange(len(r)),tgt,:2]-arr[:,0,:2])/(RS*x[-1])
  q=rel(p)[j,None,:]+d[:,:,None]*(rel(r[:,:,3:])[j,None,:]+.5*d[:,:,None]*rel(a)[j,None,:])
  rho=np.linalg.norm(q,axis=2)
 else:rho=sky
 loss=np.zeros_like(rho)
 for m,k,h,f,u,w in [(j<11,kb,1.,1-fb-fc,*ld),((j>=11)&(j<22),1/kb,kb,fb,.48,.16),(j==22,kc,1.,1-fb-fc,*ld),(j==23,1/kc,kc,fc,.5,.15)]:
  loss[m]=f*occult(rho[m]/h,k,u,w)
 return loss@(WQ/2)
def evalfit(v,scale=.09,ld=(.37,.19),step=0.,fg=.025,detail=False,ignore_sec=False,hold=0,split=False):
 x=v[:16]
 a,b,al,rv,no=inputs()
 ep=frames()
 r=state(x,np.concatenate(ep),step)
 event=r[:24];mi,ar,vr=np.split(r[24:],np.cumsum([len(no),len(al[1])]))
 er,par,sky=astro(ar,al,fg)
 vrp=-vr[:,0,5]*149597870.7/86400
 err=np.hypot(rv[2],2.8)
 gam=np.average(rv[1]-vrp,weights=err**-2)
 rvres=vrp+gam-rv[1]
 j,s,t,dt,e,y,sig=phot()
 raw=model(v,event,ld)
 sec=np.unique(s)
 sc=[];pred=raw.copy()
 use=(s!=hold)&(~((j>=11)&(j<22)) if ignore_sec else np.ones(len(s),bool))
 # Per-sector aperture factors are nuisance parameters, shared by both eclipses.
 for m in sec:
  ix=(s==m)&use
  val=(np.sum(y[ix]*raw[ix]/sig[ix]**2)+scale**-2)/(np.sum((raw[ix]/sig[ix])**2)+scale**-2)
  sc.append(val);pred[s==m]*=val
 bm=impact(mi,x)[1]
 missing=col(no,'sector',int)!=hold
 prior=np.array([(x[13]/(1+x[14])-1.16)/.17,(x[-1]-1.315)/.105])
 terms=[(pred-y)[use]/sig[use],(np.array(sc)-1)/scale,er/.038,rvres/err,prior, np.maximum(1+v[16]-np.abs(bm[missing]),0)/.035]
 if detail:
  return dict(v=v,mut=mutual(x),terms=[q@q for q in terms],n=[len(q) for q in terms],sc=sc,par=par,gamma=gam,rvrms=rms(rvres),alrms=rms(er),bmiss=bm,rmsppt=[rms((pred-y)[m])*1000 for m in [j<11,(j>=11)&(j<22),j==22,j==23]],dt=impact(event[:11],x)[0]*1440,ds=impact(event[11:22],x)[0]*1440,do=impact(event[22:],x,2)[0]*1440,bo=impact(event[22:],x,2)[1],pred=pred)
 return np.concatenate(terms)
def run(job):
 label,seed,kw=job;now=time.perf_counter()
 if seed.startswith('photo'):
  v=np.array(read(seed+'.json')['v'])
 else:v=np.r_[read('fit_'+seed+'.json')['x'],.302,.454,.006,.029]
 def fun(v):return evalfit(v,**kw)
 f=fun(v);lam=1.
 def deriv(v,f,cent=False):
  h=2.e-5
  return np.stack([((fun(v+d)-fun(v-d))/(2*h) if cent else (fun(v+d)-f)/h) for d in np.diag(h*SCALE)],axis=1)
 done=False
 for it in range(32):
  J=deriv(v,f);cost=f@f
  for k in range(16):
   step=lsq_linear(np.vstack([J,lam*np.eye(len(v))]),np.r_[-f,np.zeros(len(v))],bounds=((LOW-v)/SCALE,(HIGH-v)/SCALE),method='bvls').x
   trial=np.clip(v+step*SCALE,LOW,HIGH);w=fun(trial)
   sub=[0,1,5]
   for _ in range(4):
    du=np.linalg.lstsq(J[:,sub],-w,rcond=None)[0]
    if np.linalg.norm(J[:,sub]@du)<.002:break
    q=trial.copy();q[sub]=np.clip(q[sub]+du*SCALE[sub],LOW[sub],HIGH[sub]);ww=fun(q)
    if ww@ww>w@w:break
    trial=q;w=ww
   if w@w<cost:
    f=w;v=trial;lam=max(.01,lam/3);break
   lam*=3
   if np.linalg.norm(step)<1.e-6:break
  if cost-f@f<.002:done=True;break
 if label=='main':J=deriv(v,f,True)
 cov=np.linalg.inv(J.T@J)*np.outer(SCALE,SCALE)
 result=evalfit(v,detail=True,**kw)
 result.update(label=label,seed=seed,settings=kw,cov=cov,success=done,it=it+1,score=f@f)
 save('photo_'+label+'.json',result)
 print(label,it+1,done,'time',round(time.perf_counter()-now,2),'score',round(f@f,2),'terms',np.round(result['terms'],2),'RMS',np.round(result['rmsppt'],3),'scales',np.round(result['sc'],3),'mutual',result['mut'],'x',np.round(v,6),flush=True)
 return result
if __name__=='__main__':
 jobs=[('main','s0',{}),('second','s1',{}),('mirror','s2',{}),('far','s3',{}),('marginal','s6',{}),('hot','s0',dict(ld=(.28,.20))),('cool','s0',dict(ld=(.49,.18))),('lowG','s0',dict(fg=.010)),('highG','s0',dict(fg=.045)),('loose','s0',dict(scale=.16)),('noSec','s0',dict(ignore_sec=True))]
 with ProcessPoolExecutor(5) as pool:zz=list(pool.map(run,jobs))
