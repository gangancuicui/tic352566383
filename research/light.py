"""QLP and TESSCut photometry. Eclipse widths and times are measured independently."""
from common import *
from astropy.io import fits
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
from scipy.interpolate import CubicSpline
def curve(sec,kind='SAP_FLUX',good=True):
 with fits.open(SUR/f's{sec}.fits') as h:
  if int(h[0].header['TICID'])!=352566383:raise ValueError(sec)
  d=h[1].data
  exp=h[1].header['TIMEDEL']
  y=d[kind if kind!='det' else ('KSPSAP_FLUX' if sec<30 else 'DET_FLUX')].astype(float)
  t=d['TIME'].astype(float)
  m=np.isfinite(t+y)&(y>0)
  if good:m &= d['QUALITY']==0
  return t[m],y[m]/np.median(y[m]),exp
def occult(d,k,u=.42,v=.18):
 # Fractional loss of a limb-darkened unit disc. Split fully covered annuli.
 d=np.maximum(np.asarray(d),1e-7)
 a=np.minimum(abs(d-k),1)
 b=np.minimum(d+k,1)
 r=a[...,None]+(b-a)[...,None]*P
 mu=np.sqrt(np.maximum(0.,1-r*r))
 I=1-u*(1-mu)-v*(1-mu)**2
 w=np.arccos(np.clip((r*r+d[...,None]**2-k*k)/(2*r*d[...,None]),-1,1))
 partial=np.sum(2*r*w/np.pi*I*W,axis=-1)*(b-a)
 z=np.clip(k-d,0,1)
 inner=(1-u-v)*z**2+(u+2*v)*2/3*(1-(1-z*z)**1.5)-v*(z*z-z**4/2)
 return (inner+partial)/(1-u/3-v/6)
x,g=np.polynomial.legendre.leggauss(20)
P=(1-np.cos((x+1)*np.pi/2))/2
W=g*np.pi/4*np.sin((x+1)*np.pi/2)
@lru_cache(12)
def kernel(k,u=.42,v=.18):
 d=np.linspace(0,1+k,4001);return CubicSpline(d,occult(d,k,u,v))
def dip(t,b,s,k,frac=1.,u=.42,v=.18):
 return frac*kernel(k,u,v)(np.minimum(1+k,np.hypot(b,t*s)))
def measured(sec,tc,kind='SAP_FLUX',span=.41,deg=1,wide=False):
 t,y,exp=curve(sec,kind)
 m=abs(t-tc)<span;t=t[m];y=y[m];dt=t-tc
 L=.235 if wide else .145
 o=abs(dt)>L
 if o.sum()<5:raise ValueError((sec,tc,len(y)))
 z=np.polyval(np.polyfit(dt[o],y[o],deg),dt)
 y=y/z; sig=max(mad(y[o]-1),.00035)
 ok=~o|(abs(y-1)<5*sig)
 return dt[ok],y[ok],exp,sig
def empirical(sec,tc,kind='SAP_FLUX',span=.41,deg=1,wide=False):
 dt,y,exp,sig=measured(sec,tc,kind,span,deg,wide)
 g,w=np.polynomial.legendre.leggauss(13)
 x=dt[:,None]+exp*g/2
 def profile(par,x):
  off,depth,half,power=par[:4]
  return depth*(np.logaddexp(0.,60*(1-((x-off)/half)**2))/60)**power
 def model(par):
  return np.polynomial.polynomial.polyval(dt,par[4:])*(1-profile(par,x)@(w/2))
 p0=[0,max(.003,1-np.min(y)),.20 if wide else .11,1.2,1.]+[0.]*deg
 lo=[-.07,.00001,.031,.18,.93]+[-1.]*deg
 hi=[.07,.35,.28,6.,1.07]+[1.]*deg
 sol=least_squares(lambda p:(y-model(p))/sig,p0,bounds=(lo,hi),loss='soft_l1',f_scale=2.,ftol=2e-7,max_nfev=1000)
 if not sol.success:raise ValueError(sol.message)
 off,depth,half,power=sol.x[:4]; res=y-model(sol.x)
 cov=np.linalg.pinv(sol.jac.T@sol.jac)*max(1,(mad(res)/sig)**2)
 err=np.sqrt(np.diag(cov))
 return dict(sector=sec,tc=tc+off,err_min=err[0]*1440,depth=depth,sd=err[1],duration_hr=48*half,fwhm_hr=48*half*np.sqrt(1-.5**(1/power)),power=power,mad=mad(res),n=len(y),exptime=round(86400*exp))
def events():
 a=[]; allrows=[]; selection=[]
 for i in [0,1,2,3,55,56,57,211,212,213,214,1001,1002]:
  sec=13 if i<5 else 27 if i<60 else 67 if i<215 else i-900
  tc={1001:4110.439,1002:4140.626,214:3148.805}.get(i,T0+i*6.9702)
  wide=i==1002
  for name,kind,span,deg in [('sap','SAP_FLUX',.45,1),('det','det',.45,1),('quadratic','SAP_FLUX',.50,2),('short','SAP_FLUX',.344,1)]:
   r=empirical(sec,tc,kind,span,deg,wide)
   r.update(cycle=i if i<999 else '',type='inner' if i<999 else 'outer',method=name)
   allrows.append(r)
   if name=='sap':
    a.append(r)
    print(sec,i,*[round(r[n],6) for n in ['tc','err_min','depth','duration_hr','fwhm_hr','power','mad']])
 write('tess_events.csv',a);write('tess_methods.csv',allrows)
 for sec in SECTORS:
  t,y,exp=curve(sec)
  for k in range(round((t[0]-T0)/H),round((t[-1]-T0)/H)+1):
   mid=T0+6.9702*k
   if mid<t[0]-.2 or mid>t[-1]+.2:continue
   m=abs(t-mid)<.21
   b=(abs(t-mid)>.25)&(abs(t-mid)<.50)
   # worst 45-min box in a timing search window, excluding isolated low points
   tt=np.arange(mid-.15,mid+.151,.006)
   zz=np.polyfit(t[b]-mid,y[b],1) if b.sum()>4 else None
   L=[1-np.median(y[abs(t-c)<.016])/np.polyval(zz,c-mid) for c in tt if zz is not None and (abs(t-c)<.016).sum()>=max(1,.016/exp)]
   selection.append(dict(sector=sec,k=k,btjd=mid,n=m.sum(),box_fraction=len(L)/len(tt),worst=max(L) if L else '',overlap=int(abs(mid-4110.439)<.5)))
 write('coverage.csv',selection)
def secondary():
 for sec in [13,27,67,94,101,102,103]:
  t,y,exp=curve(sec);d=y/median_filter(y,int(.73/exp)|1)-1
  pp=(t-T0)/6.9702
  m=(abs(pp-np.round(pp))>.05)&(abs(t-4110.44)>.23)&(abs(t-4140.63)>.23)
  print('secondary search',sec)
  for group in np.split(np.where(m&(d<-.0045))[0],np.where(np.diff(t[m&(d<-.0045)])>.052)[0]+1):
   if len(group)>.028/exp and np.median(d[group])<-.005:print(round(np.mean(t[group]),4),len(group),round(np.median(d[group]),4),round(np.mean(pp[group])%1,4))
if __name__=='__main__':events();secondary()

