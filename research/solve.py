"""Joint fit to position, RV and eclipse summaries, with optional flux refinement."""
from orbit import *
from scipy.optimize import lsq_linear
import time,sys
@lru_cache
def inputs():
 a=rows(OUT/'inner.csv');b=rows(OUT/'secondary.csv')
 al=scans();rv=radial();no=[t for t in rows(OUT/'coverage.csv') if int(t['sector'])>=94 and float(t['box_fraction'])>=.94 and t['overlap']=='0']
 return a,b,al,rv,no
def frames():
 a,b,al,rv,no=inputs()
 return [col(a,'tc'),col(b,'tc'),np.array([4110.43852,4140.62553]),col(no,'btjd'),al[1],rv[0]]
def calc(x,step=.16,retro=False,fc=.035,flip=False,coarse=False,outer=True,weight=1.,full=False,hold='',geom=None):
 a,b,al,rv,no=inputs();epochs=frames()
 r=state(x,np.concatenate(epochs),step,retro)
 prim,sec,ot,miss,ar,vr=np.split(r,np.cumsum(list(map(len,epochs)))[:-1])
 dt,bi,v,z=impact(prim,x)
 ds,bs,vs,zs=impact(sec,x)
 do,bo,vo,zo=impact(ot,x,2)
 dm,bm,vm,zm=impact(miss,x)
 er,par,sky=astro(ar,al,fc)
 rvpred=-vr[:,0,5]*149597870.7/86400
 if flip:rvpred=-rvpred
 err=np.hypot(rv[2],2.8)
 gamma=np.average(rv[1]-rvpred,weights=err**-2)
 drv=rvpred+gamma-rv[1]
 sid=col(a,'sector',int)
 timing=dt*1440
 second=ds*1440
 # speed and separation from the light curve are correlated within a sector.
 mask=sid!=hold
 terms=[]
 terms.append(timing[mask]/(np.hypot(col(a,'err_min'),.48 if not coarse else 4.)[mask]))
 terms.append(second[mask]/np.hypot(col(b,'err_min'),6 if not coarse else 15)[mask])
 vals=[]
 for s,db in [(13,.155),(27,.048),(67,.13)]:
  m=sid==s
  if s==hold:continue
  vals.extend([(np.mean(abs(bi[m]))-np.mean(col(a,'b')[m]))/db,(np.mean(v[m])-np.mean(col(a,'speed')[m]))/.55])
 terms.append(np.r_[vals,np.maximum(1.32-abs(bm),0)/.05])
 terms.extend([er/(weight*.038),drv/err])
 terms.append(np.array([(x[13]/(1+x[14])-1.16)/.17,(x[15]-1.315)/.105]))
 if outer:
  # Target centre along the observed chord. Use a fixed sky axis in the initial wide search.
  d=apparent(ot); proj=(d[:,2,:2]-d[:,0,:2])/(x[-1]*RS)
  p,u,n=basis(90,x[8])
  mid=proj@p[:2]
  side=proj@n[:2]
  if coarse:terms.append(np.r_[mid/.45,side/1.3])
  else:terms.append(np.r_[do*1440/np.array([2.0,6.]),(abs(bo)-[.84,.56])/[.19,.30],(vo-[9.8,7.0])/[1.8,1.6]])
 if geom is not None:terms=geom(terms,prim,sec,ot,x,miss)
 if full:return dict(dt=timing,ds=second,bi=bi,vi=v,miss=bm,do=do*1440,bo=bo,vo=vo,zo=zo,rv=drv,gamma=gamma,al=er,plx=par[-1],linear=par,sky=sky,terms=[float(w@w) for w in terms],mutual=mutual(x,retro))
 return np.concatenate(terms)
def fit(x,step=.16,stop=20,coarse=False,verbose=False,lock=(),**kw):
 # Local trust steps, with repeated clock correction after geometry changes.
 x=x.copy()
 ids=np.array([i for i in range(len(x)) if NAMES[i] not in lock])
 def fun(x):return calc(x,step,coarse=coarse,**kw)
 v=fun(x);lam=.5
 def jac(x,v):
  D=3e-5
  return np.stack([(fun(x+j)-v)/D for j in np.diag(STEP*D)[ids]],axis=1)
 for it in range(stop):
  J=jac(x,v);cost=v@v
  if verbose:print('step',it,round(cost,2),np.round(x,5),flush=True)
  ind=[0,1] if not kw.get('outer',True) else [0,1,list(ids).index(5)]
  # Precondition near-degenerate period/phase directions.
  for trial in range(14):
   lo,hi=((LO-x)/STEP)[ids],((HI-x)/STEP)[ids]
   rhs=np.r_[-v,np.zeros(len(ids))]
   du=lsq_linear(np.vstack([J,lam*np.eye(len(ids))]),rhs,bounds=(lo,hi),method='bvls').x
   y=x.copy();y[ids]+=du*STEP[ids];f=fun(y)
   for k in range(3):
    add=np.linalg.lstsq(J[:,ind],-f,rcond=None)[0]
    if np.linalg.norm(J[:,ind]@add)<.001:break
    z=y.copy();ii=ids[ind]
    z[ii]=np.clip(y[ii]+add*STEP[ii],LO[ii],HI[ii])
    h=fun(z)
    if h@h>=f@f:break
    y=z;f=h
   if f@f<cost:
    v=f;x=y;lam=max(.00005,lam/3)
    break
   if np.linalg.norm(du)<1.e-6:break
   lam*=4
  if cost-v@v<.00015:break
 return x,v@v,J
def summary(label,x,step,**kw):
 z=calc(x,step,full=True,**kw)
 s=dict(label=label,step=step,score=sum(z['terms']),mut=z['mutual'],rms_t=rms(z['dt']),rms_s=rms(z['ds']),al=rms(z['al']),rv=rms(z['rv']),**dict(zip(NAMES,x)))
 print(label,np.round([s[k] for k in ['score','mut','rms_t','rms_s','al','rv']],4),np.round(z['terms'],2),np.round(x,5),flush=True)
 print('b',np.round(z['bi'][[0,5,8]],3),'no', np.round(z['miss'][[0,-1]],3),'outer',np.round(np.r_[z['do'],z['bo'],z['vo']],4),flush=True)
 return s
def run_one(arg):
 ii,di,io,retro=arg
 x=SEED.copy();x[11]=ii;x[12]=di;x[7]=io;x[5]=80.89
 x=seed_clock(x,.18,retro)
 kw=dict(retro=retro)
 z,c,J=fit(x,.18,coarse=True,stop=22,**kw)
 y,c,J=fit(z,.13,stop=19,**kw)
 return summary(f'{ii}_{di}_{io}_{int(retro)}',y,.13,**kw)
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 jobs=[(a,b,c,False) for a in [89.,91.] for b in [-6.,6.]for c in [91.5,88.5]]
 jobs +=[(89.,6.,91.5,True),(91.,-6.,88.5,True)]
 with ProcessPoolExecutor(5) as pool:results=list(pool.map(run_one,jobs))
 write('search.csv',sorted(results,key=lambda r:r['score']))
