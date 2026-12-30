"""WHFast stability integration of the local solution sampled at ten-year intervals."""
from common import *
from orbit import initial, OUT as AUD
import json,time
def test(nyears=100000,step=.16):
 v=read('photo_main.json')['v']
 s=initial(v[:16]);s.integrator='whfast';s.dt=step
 E=s.energy();L=np.array(list(s.angular_momentum()));t0=time.perf_counter()
 data=[]
 for j in range(nyears//10+1):
  if j:s.integrate(j*3652.5,exact_finish_time=0)
  a,b,c=s.particles
  o1=b.orbit(primary=a);o2=c.orbit(primary=s.com(first=0,last=2))
  ang=np.arccos(np.cos(o1.inc)*np.cos(o2.inc)+np.sin(o1.inc)*np.sin(o2.inc)*np.cos(o1.Omega-o2.Omega))
  data.append([s.t/365.25,s.energy()/E-1,np.linalg.norm(np.array(list(s.angular_momentum()))-L)/np.linalg.norm(L),o1.a,o2.a,o1.e,o2.e,np.rad2deg(ang)])
  if j in [10,100,1000,5000,10000]:print('yrs, sec',j*10,time.perf_counter()-t0,flush=True)
  if min(o1.a,o2.a)<0 or max(o1.e,o2.e)>=1:raise ValueError('unbound')
 x=np.array(data)
 print('dt',step,'last, min, max',x[-1],x.min(axis=0),x.max(axis=0),flush=True)
 np.savetxt(AUD/f'whfast_{step}.csv',x,delimiter=',',header='year,dE_over_E,dL_over_L,a1,a2,e1,e2,imut_deg',comments='')
def check():
 v=read('photo_main.json')['v']
 rows=[]
 for dt in [.16,.08]:
  s=initial(v[:16]);s.integrator='whfast';s.dt=dt
  s.init_megno(seed=352566383)
  for y in [100,500,1000,2000]:
   s.integrate(365.25*y,exact_finish_time=0)
   rows.append(dict(step=dt,yr=y,megno=s.megno()))
   print(rows[-1],flush=True)
 write('megno.csv',rows)
if __name__=='__main__':
 test()
 test(5000,.08)

 check()
