"""Archival passband-independent dynamical control. No observing schedule."""
from photofit import *
from scipy.signal import find_peaks
def solution(tag='main'):
 return np.array(read('photo_'+tag+'.json')['v'])
def losses(v,r,u=.37,w=.19):
 x=v[:16];rb,rc,fb,fc=v[16:];p=apparent(r)/(x[-1]*RS)
 rad=[1,rb,rc];frac=[1-fb-fc,fb,fc]
 out={}
 for i,k in [(0,1),(0,2),(1,2)]:
  d=np.linalg.norm(p[:,k,:2]-p[:,i,:2],axis=1)
  for first,back in [(k,i),(i,k)]:
   active=(d<rad[i]+rad[k])&(p[:,first,2]>p[:,back,2])
   y=np.zeros(len(d))
   if np.any(active):
    ld=(u,w) if back==0 else (.48,.16) if back==1 else (.50,.15)
    y[active]=frac[back]*occult(d[active]/rad[back],rad[first]/rad[back],*ld)
   out['ABC'[first]+'on'+'ABC'[back]]=y
 return out
def assigned(v,r):
 a=losses(v,r);y=np.array(list(a.values()))
 if np.any((y>0).sum(axis=0)>1):raise ValueError('Simultaneous eclipses require a joint occultation treatment')
 return np.sum(y,axis=0),np.where(np.max(y,axis=0)>0,np.array(list(a))[np.argmax(y,axis=0)],'none')
def events(v,j):
 x=v[:16]
 k=np.arange(-530,395)
 t=1657.16+(k+j*.5)*6.9702
 for it in range(7):
  r=state(x,t);dt,b,s,z=impact(r,x);t+=dt
 if np.max(abs(dt))>1e-6 or np.any(z*(-1)**j<0):raise ValueError(('cycle error',np.max(abs(dt))))
 l=losses(v,r)
 return k,t,b,s,l['AonB' if j else 'BonA']
def pole(v,years=36,step=0.):
 # Use the inner angular momentum around the conserved total, insensitive to rotation of the sky axes.
 x=v[:16];t=REF-np.arange(0,years*365.25,16.)
 r=state(x,t,step)
 L=np.array(list(initial(x).angular_momentum()));L/=np.linalg.norm(L)
 d=r[:,1]-r[:,0]
 h=np.cross(d[:,:3],d[:,3:]);h/=np.linalg.norm(h,axis=1)[:,None]
 q=h[0]-L*(L@h[0]);q/=np.linalg.norm(q);w=np.cross(L,q)
 ang=np.unwrap(np.arctan2(h@w,h@q))
 beta=np.polyfit((t-REF)/365.25,ang,1)
 return abs(2*np.pi/beta[0]),t,ang,h
def mean_periods(x):
 t=np.arange(1657.16,4178.,.6)
 r=state(x,t)
 qs=[r[:,1]-r[:,0],r[:,2]-(r[:,0]+x[14]*r[:,1])/(1+x[14])]
 val=[]
 for d in qs:
  a=d[0,:3]/np.linalg.norm(d[0,:3])
  b=np.cross(a,d[0,3:]);b=np.cross(b,a)/np.linalg.norm(b)
  ang=np.unwrap(np.arctan2(d[:,:3]@b,d[:,:3]@a))
  val.append(2*np.pi/np.polyfit(t,ang,1)[0])
 return val
def outer_archive(v):
 x=v[:16];times=np.arange(-1850.,4395.,.05)
 r=state(x,times);p=apparent(r)/(x[-1]*RS)
 buf=[]
 for i,k,limit in [(0,2,1+v[17]),(1,2,v[16]+v[17])]:
  d=np.linalg.norm(p[:,i,:2]-p[:,k,:2],axis=1)
  peaks=find_peaks(-d)[0];tt=times[peaks[d[peaks]<limit+.5]]
  for _ in range(6):
   rr=state(x,tt)
   a=apparent(rr);b=(a[:,k,:2]-a[:,i,:2])
   vel=rr[:,k,3:5]-rr[:,i,3:5];dt=-np.sum(b*vel,axis=1)/np.sum(vel**2,axis=1);tt+=dt
  # Use a direct grid through every candidate, including slow and asymmetric conjunctions.
  grid=np.arange(-.95,.951,.002);tg=tt[:,None]+grid[None,:]
  ss=state(x,tg.ravel());pp=apparent(ss)
  sep=np.linalg.norm(pp[:,k,:2]-pp[:,i,:2],axis=1).reshape(tg.shape)/(x[-1]*RS)
  flux=losses(v,ss)
  for j,t0 in enumerate(tt):
   z=int(np.argmin(sep[j]))
   if sep[j,z]>limit+.3 or abs(grid[z])>.4:continue
   ins=sep[j]<limit
   lab='Con'+'AB'[i] if pp[j*len(grid)+z,k,2]>pp[j*len(grid)+z,i,2] else 'AB'[i]+'onC'
   buf.append(dict(btjd=t0,utc=utc(t0).isot,kind=lab,d=sep[j,z],limit=limit,depth=np.max(flux[lab].reshape(tg.shape)[j]),start=tg[j,ins][0] if ins.any() else '',end=tg[j,ins][-1] if ins.any() else '',h=ins.sum()*.048))
 return sorted(buf,key=lambda r:r['btjd'])
def params(v):
 x=v[:16];ma=x[13]/(1+x[14]);mi=x[13]
 return dict(MA=ma,MB=ma*x[14],MC=x[4]*mi,RA=x[-1],RB=x[-1]*v[16],RC=x[-1]*v[17],mutual=mutual(x),ein=np.hypot(*x[2:4]),fB=v[18],fC=v[19])
def main():
 v=solution(); x=v[:16];z=read('photo_main.json')
 pin,po=mean_periods(x);T,t,ang,h=pole(v)
 print(params(v),pin,po,T,flush=True)
 save('reference.json',dict(**params(v),mean_pin=pin,mean_pout=po,pole_period=T))
 write('pole.csv',[dict(btjd=tt,angle_rad=th,hx=hh[0],hy=hh[1],hz=hh[2]) for tt,th,hh in zip(t,ang,h)])
 write('elements.csv',[dict(name=k,value=a,local_sd=s)for k,a,s in zip(ALL,v,np.sqrt(np.diag(z['cov'])))])
 a=[]
 for j in range(2):
  k,t,b,s,dep=events(v,j)
  a.extend([dict(k=i,secondary=j,btjd=tt,b=bb,speed=ss,depth=dd)for i,tt,bb,ss,dd in zip(k,t,b,s,dep)if -1850<tt<4395])
 write('inner_history.csv',sorted(a,key=lambda r:r['btjd']))
 w=outer_archive(v);write('outer_history.csv',w)
 print([(a['kind'],round(a['btjd'],3),round(a['depth'],3),round(a['h'],2))for a in w if a['depth']>0],flush=True)
 rr=[]
 for f in sorted(OUT.glob('photo_*.json')):
  if f.stem.startswith('photo_omit'):continue
  r=read(f.name);v1=np.array(r['v'])
  periods=mean_periods(v1[:16])
  rr.append(dict(label=r['label'],cost=r['score'],**params(v1),mean_pin=periods[0],mean_pout=periods[1],pole=pole(v1,step=.12)[0],rv_rms=r['rvrms'],al_rms=r['alrms'],pri_rms=rms(r['dt']),sec_rms=rms(r['ds']),**dict(zip(['primary','secondary','S101','S102'],r['rmsppt']))))
 write('models.csv',rr)
if __name__=='__main__':main()

