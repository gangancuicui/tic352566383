"""Independent 1PN EIH local check via DOP853, order-reduced acceleration in harmonic coordinates.
Convention cross-check: https://github.com/dtamayo/reboundx/blob/main/src/gr_full.c
"""
from common import *
import json, math
from orbit import initial,state,REF,impact
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
x=np.array(read('photo_main.json')['v'][:16])
s=initial(x)
t=col(rows(OUT/'inner.csv'),'tc')
mu=[p.m*G for p in s.particles]
r0=np.r_[[p.xyz+p.vxyz for p in s.particles]].ravel()
def dot(a,b):return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def diff(a,b):return (a[0]-b[0],a[1]-b[1],a[2]-b[2])
C=173.144632674
def rhs(time,y,rel):
 r=[y[:3],y[6:9],y[12:15]]
 v=[y[3:6],y[9:12],y[15:18]]
 pot=[0.]*3;acc=[[0.]*3 for i in range(3)]
 pairs=[]
 for i,j in [(0,1),(0,2),(1,2)]:
  a=diff(r[i],r[j]);inv=1/math.sqrt(dot(a,a))
  pot[i]+=mu[j]*inv;pot[j]+=mu[i]*inv
  for k in range(3):
   val=inv**3*a[k]
   acc[i][k]-=mu[j]*val;acc[j][k]+=mu[i]*val
  if rel:pairs.extend([(i,j,a,inv),(j,i,diff(r[j],r[i]),inv)])
 corr=[[0.]*3 for i in range(3)]
 if rel:
  vs=[dot(z,z) for z in v]
  for i,j,d,b in pairs:
   a=4*pot[i]+pot[j]-vs[i]-2*vs[j]+4*dot(v[i],v[j])+1.5*(dot(d,v[j])*b)**2+dot(d,acc[j])/2
   w=4*dot(d,v[i])-3*dot(d,v[j])
   for k in range(3):
    corr[i][k]+=mu[j]*b/C**2*((a*d[k]+w*(v[i][k]-v[j][k]))*b*b+3.5*acc[j][k])
 return [z for i in range(3) for z in (*v[i],*(acc[i][k]+corr[i][k] for k in range(3)))]

def compute(rel,tol):
 sol=solve_ivp(rhs,(0,t[-1]-REF+.1),r0,args=(rel,),method='DOP853',rtol=tol,atol=tol*.01,t_eval=t[1:]-REF)
 if not sol.success:raise ValueError(sol.message)
 tt=t[1:]
 return tt+impact(sol.y.T.reshape(-1,3,6),x)[0]
if __name__=='__main__':
 if t[0]>=REF or t[1]<REF:raise ValueError("unexpected integration boundary")
 ref=t[1:]+impact(state(x,t[1:]),x)[0]
 out=[]
 for tol in [1.e-12,1.e-13]:
  new=compute(False,tol);pn=compute(True,tol)
  raw=(pn-new)*1440
  resid=raw-np.polyval(np.polyfit(t[1:],raw,1),t[1:])
  print('tol, Newtonian vs REBOUND max min, GR end, RMS, max min',tol,max(abs(new-ref))*1440,raw[-1],rms(resid),max(abs(resid)),flush=True)
  out.extend(dict(tol=tol,tc=tt,t_rebound=q,t_dop=n,t_eih=p,dt_min=d,detrended_min=e)for tt,q,n,p,d,e in zip(t[1:],ref,new,pn,raw,resid))
 write('gr.csv',out)
