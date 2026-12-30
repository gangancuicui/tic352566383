"""Independent frequency tests, Ca II line profiles and Gaia diagnostics."""
from predict import *
from astropy.timeseries import LombScargle
import zipfile
from scipy.signal import find_peaks
CA=np.array([850.035,854.444,866.452])
def readspec(rec):
 a={};grid=np.arange(-190,201,8.)
 with zipfile.ZipFile(SUR/'EPOCH_SPECTRUM_RVS.dat') as z:
  for name in z.namelist():
   r=list(csv.DictReader(io.StringIO(z.read(name).decode())))
   wave=col(r,'wavelength');flux=np.array([float(k['flux'] or 'nan') for k in r])
   if not np.allclose(wave,846+.025*np.arange(961)) or r[0]['source_id']!=ID:raise ValueError(name)
   a[r[0]['transit_id']]=np.interp(CA[:,None]*(1+grid[None,:]/299792.458),wave,1-flux)
 if len(a)!=len(rec):raise ValueError('spectral count')
 return grid,np.array([a[r['transit_id']] for r in rec])
def rvs(v):
 x=v[:16]; t,y,err=radial();r=state(x,t); gamma=read('photo_main.json')['gamma']
 vel=-r[:,:,5]*149597870.7/86400
 oc=(vel[:,0]+x[14]*vel[:,1])/(1+x[14]);ic=vel[:,0]-oc
 obs=gaia('PARAMETERS_RVS_SINGLE');grid,prof=readspec(obs)
 basis=np.stack([np.ones(len(t)),ic,oc],axis=1)
 w=1/np.hypot(err,2.8);out=[]
 for name,cols in [('static',[0]),('inner',[0,1]),('outer',[0,2]),('both',[0,1,2])]:
  A=basis[:,cols];cf=np.linalg.lstsq(A*w[:,None],w*y,rcond=None)[0]
  residual=y-A@cf
  out.append(dict(model=name,rms=rms(residual),chi2=np.sum((w*residual)**2),offset=cf[0],kin=cf[cols.index(1)] if 1 in cols else '',kout=cf[cols.index(2)] if 2 in cols else ''))
 write('velocity_comparison.csv',out)
 ls=LombScargle(t,y,1/w)
 f,p=ls.autopower(minimum_frequency=1/160,maximum_frequency=1.,samples_per_peak=30)
 peaks=find_peaks(p)[0];peaks=peaks[np.argsort(p[peaks])[::-1]]
 write('rv_peaks.csv',[dict(rank=i+1,period=1/f[j],power=p[j])for i,j in enumerate(peaks[:20])])
 write('velocity.csv',[dict(transit_id=q['transit_id'],btjd=a,rv=b,sigma=c,predicted=d+gamma,inner=e,outer=f,rvB=g+gamma,rvC=h+gamma)for q,a,b,c,d,e,f,g,h in zip(obs,t,y,err,vel[:,0],ic,oc,vel[:,1],vel[:,2])])
 print('RV',out)
 # Removing a per-epoch linear continuum from data and model prevents it carrying velocity information.
 def center(y):
  valid=np.isfinite(y);n=valid.sum(axis=1)
  if np.min(n)<8:raise ValueError(('line coverage',np.min(n)))
  off=grid-(grid*valid).sum(axis=1)[:,None]/n[:,None]; y=np.nan_to_num(y)
  return (y-y.sum(axis=1)[:,None]/n[:,None]-(y*off).sum(axis=1)[:,None]*off/((off**2)*valid).sum(axis=1)[:,None])*valid
 folds=np.cumsum(np.r_[True,np.diff(t)>1])%5
 samples=[];coef=[];best=None
 for line in ['stack',0,1,2]:
  if line=='stack':
   n=np.isfinite(prof).sum(axis=1);a=np.nansum(prof,axis=1)/np.where(n>0,n,np.nan)
  else:a=prof[:,line,:]
  ok=np.isfinite(a);Y=center(a)
  for name,lock in [('static',{1:0.,2:0.}),('outer',{1:0.}),('inner',{2:0.}),('reversed',{2:-1.}),('both',{}),('locked',{1:1.,2:1.})]:
   if line!='stack' and name!='both':continue
   def loss(pars):
    g,ki,ko,sd,d,s2,a2=pars
    q=grid[None,:]-(g+ki*ic+ko*oc)[:,None]
    mod=d*np.exp(-.5*(q/sd)**2)+a2*np.exp(-.5*(q/s2)**2)
    return Y-center(np.where(ok,mod,np.nan))
   def fitted(use,seed):
    guess=seed.copy()
    for i,w0 in lock.items():guess[i]=w0
    ids=[i for i in range(7) if i not in lock]
    def par(z):
     pp=guess.copy();pp[ids]=z;return pp
    bounds=([ -40.,-.1,-2,5,.0,32,.0],[65.,2.,2.,40.,.9,160.,.55])
    sol=least_squares(lambda z:loss(par(z))[use].ravel(),guess[ids],bounds=[np.array(k)[ids]for k in bounds],max_nfev=300,loss='soft_l1',f_scale=.11)
    if not sol.success:raise ValueError(sol.message)
    p=par(sol.x);return p,loss(p)
   params,res=fitted(t==t,np.array([7.,1.,1.,15.,.37,55.,.14]))
   pred=np.zeros_like(Y)
   for jj in range(5):
    m=folds==jj;pp,rr=fitted(~m,params);pred[m]=rr[m]
   coef.append(dict(line=line,model=name,in_rms=rms(res[ok]),cv_rms=rms(pred[ok]),**dict(zip(['gamma','inner','outer','sigma1','depth1','sigma2','depth2'],params))))
   print(line,name,np.round(params[:3],4),round(rms(pred[ok]),6))
   if line=='stack' and name=='both':
    for i in range(len(t)):
     for j in np.where(ok[i])[0]:
      samples.append(dict(btjd=t[i],grid=grid[j],depth=Y[i,j],model=Y[i,j]-res[i,j],residual=pred[i,j]))
 write('lines.csv',coef);write('line_profiles.csv',samples)
def alfit(v):
 x=v[:16];al=scans();a,t,y,A=al
 delta,par,sky=astro(state(x,t),al,.025)
 null,c=project(A,y);alt=scan_search(al)
 print('along scan',len(a),sum(row[5]for row in a),rms(null),rms(delta),par[-1],alt[0])
 write('astrometry.csv',[dict(transit_id=q[0],btjd=tt,nccd=q[-1],angle=q[2],plx_factor=q[3],al=yy,five=-r0,orbital=p,residual=-r1) for q,tt,yy,r0,p,r1 in zip(a,t,y,null,sky,delta)])
def fit_metrics(v):
 x=v[:16];a,b,al,rv,no=inputs()
 z=read('photo_main.json');j,s,t,dt,ew,y,sig=phot()
 write('photofit.csv',[dict(sequence=m,sector=n,btjd=t1+d,seconds=e*86400,loss=yy,error=se,model=p)for m,n,t1,d,e,yy,se,p in zip(j,s,t,dt,ew,y,sig,z['pred'])])
 ep=frames();r=state(x,np.concatenate(ep[:3]))
 aout=[];sums=[]
 for tag,rr,index in [('primary',a,0),('secondary',b,1)]:
  jj=col(rr,'k');tt=col(rr,'tc');ii=slice(11*index,11*(index+1))
  d,bi,sp,zz=impact(r[ii],x)
  bary=(r[ii,0,2]+x[14]*r[ii,1,2])/(1+x[14])
  delay=-bary/C
  line=np.polyfit(jj,tt,1);oc=tt-np.polyval(line,jj)
  etv=oc-delay+np.polyval(np.polyfit(jj,delay,1),jj)
  sums.append(dict(tag=tag,period=line[0],t0=line[1],span_min=np.ptp(oc)*1440,rms_min=rms(oc)*1440,ltte_rms=rms(etv)*1440,model_rms=rms(d)*1440))
  aout.extend(dict(tag=tag,sector=q['sector'],k=q['k'],btjd=tt[i],err_min=q['err_min'],pred=tt[i]+d[i],oc_min=oc[i]*1440,ltte=delay[i]*1440,residual_min=-d[i]*1440,b=bi[i],v=sp[i])for i,q in enumerate(rr))
 write('timing.csv',aout);write('ephemeris.csv',sums);print(sums)
if __name__=='__main__':
 v=solution();fit_metrics(v);alfit(v);rvs(v)

