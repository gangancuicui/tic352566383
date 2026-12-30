"""Target-specific Jacobi integrator using east, north and +z toward Earth.
Scans, Gauss-law orbital initialization and common units adapted from the
workspace TIC201634173 research. No orbit or flux measurements reused.
"""
from common import *
import rebound
from scipy.optimize import minimize_scalar
REF=1657.16
NAMES='tau pin k h ratio pout ecc incl node omega tp iin delta mAB q RA'.split()
SEED=np.array([1657.16,6.97,-.006,0.,.465,80.415,.232,92.43,16.35,122.24,1620.38,89.,5.,1.62,.35,1.25])
STEP=np.array([.012,.0008,.005,.01,.06,.25,.04,1.,3.,8.,1.8,1.,2.,.15,.04,.06])
LO=np.array([1656.82,6.79,-.07,-.10,.18,77.,.015,78.,-20.,5.,1598.,75.,-32.,.75,.13,.7])
HI=np.array([1657.5,7.13,.07,.10,1.05,84.,.55,105.,55.,245.,1645.,105.,32.,3.2,.73,2.1])
def basis(i,O):
    i,O=np.deg2rad([i,O])
    p=np.array([np.sin(O),np.cos(O),0])
    q=np.array([np.cos(O)*np.cos(i),-np.sin(O)*np.cos(i),-np.sin(i)])
    return p,q,np.cross(p,q)


def initial(x,step=0.,retro=False):
    tau,pi,k,h,ratio,po,e,i,O,w,tp,ii,di,mi,q,ra=x
    p,v,n=basis(i,O)
    w=np.deg2rad(w)
    ui,vi,_=basis(ii,O+di+(180 if retro else 0))
    ui,vi=-ui,-vi
    # Inner mean longitude is pi/2 at nominal tau in this basis.
    z=np.arctan2(h,k)
    def kepler(P,m,e,w,M,p,v):
        a=(G*m*(P/(2*np.pi))**2)**(1/3)
        E=M
        for _ in range(10):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        u=np.cos(w)*p+np.sin(w)*v
        j=(-np.sin(w)*p+np.cos(w)*v)*np.sqrt(1-e*e)
        r=a*((np.cos(E)-e)*u+np.sin(E)*j)
        vel=(2*np.pi*a/P)*(-np.sin(E)*u+np.cos(E)*j)/(1-e*np.cos(E))
        return np.r_[r,vel]
    rel=kepler(pi,mi,np.hypot(k,h),z,2*np.pi*(REF-tau)/pi+np.pi/2-z,ui,vi)
    outer=-kepler(po,mi*(1+ratio),e,w,2*np.pi*(REF-tp)/po,p,v)
    sim=rebound.Simulation()
    sim.G=G
    for mass,state in [(mi/(1+q),-q*rel/(1+q)),(mi*q/(1+q),rel/(1+q)),(mi*ratio,outer)]:
        sim.add(m=mass,x=state[0],y=state[1],z=state[2],vx=state[3],vy=state[4],vz=state[5])
    sim.move_to_com()
    if step:
        sim.integrator='whfast';sim.dt=step
    else:sim.integrator='ias15'
    return sim

def scans():
    a=[]
    for r in gaia('ASTROMETRY'):
        use=np.array([s=='true' for s in r['used_by_agis_al'].strip('()').split(', ')])
        if use.sum()<4:continue
        def med(key):
            v=np.array([float(i) if i not in ('null','') else np.nan for i in r[key].strip('()').split(', ')])
            return np.median(v[use])
        a.append([r['transit_id'],(med('obs_time_tcb')+float(r['obs_time_bary_corr']))/8.64e13,med('scan_pos_angle'),float(r['parallax_factor_al']),med('centroid_pos_al'),int(use.sum())])
    a.sort(key=lambda r:r[1])
    time,ang,fp,pos,count=np.array([r[1:] for r in a]).T
    if not np.all(np.isfinite([time,ang,fp,pos])):raise ValueError('nonfinite Gaia observation')
    t=btcb(time)
    east,north=np.sin(np.deg2rad(ang)),np.cos(np.deg2rad(ang))
    yr=time/365.25-7.5
    return a,t,pos,np.c_[east,north,east*yr,north*yr,fp]

def project(A,pos):
    cf=np.linalg.lstsq(A,pos,rcond=None)[0]
    return A@cf-pos,cf

def scan_search(al):
    a,t,pos,A=al
    e,n=A[:,:2].T
    def objective(f):
        y=(t-t[0])*2*np.pi*f
        c,s=np.cos(y),np.sin(y)
        return rms(project(np.c_[A,e*c,n*c,e*s,n*s],pos)[0])
    f=np.linspace(1/500,1/10,6001)
    score=np.array([objective(z) for z in f])
    ix=np.argsort(score)
    best=[]
    for i in ix:
        if all(abs(f[i]-1/r['period'])>1/np.ptp(t) for r in best):
            fit=minimize_scalar(objective,bounds=(f[max(0,i-1)],f[min(i+1,len(f)-1)]),method='bounded',options={'xatol':1e-12})
            best.append(dict(period=1/fit.x,rms_mas=fit.fun))
        if len(best)==6:break
    write('al_search.csv',best)
    return best


def state(x,t,step=0.,retro=False):
    t=np.array(t);out=np.empty((len(t),3,6))
    order=np.argsort(t)
    for seq in [order[t[order]<REF][::-1],order[t[order]>=REF]]:
        if not len(seq):continue
        sim=initial(x,step,retro)
        a,b,c=sim.particles
        for j in seq:
            sim.integrate(t[j]-REF)
            out[j]=[[o.x,o.y,o.z,o.vx,o.vy,o.vz] for o in (a,b,c)]
    return out
def apparent(r):
    # First-order differential light time in system barycentric frame.
    return r[:,:,:3]+r[:,:,2:3]*r[:,:,3:]/C
def impact(r,x,body=1):
    p=apparent(r)
    d=(p[:,body,:2]-p[:,0,:2])/(RS*x[-1])
    u=(r[:,body,3:5]-r[:,0,3:5])/(RS*x[-1])
    sp=np.linalg.norm(u,axis=1)
    dx=(u*d).sum(axis=1)/sp
    b=(u[:,0]*d[:,1]-u[:,1]*d[:,0])/sp
    return -dx/sp,b,sp,p[:,body,2]-p[:,0,2]
def astro(r,al,fc=.035,fb=.004):
    _,t,pos,A=al
    centre=(1-fb-fc)*r[:,0,:2]+fb*r[:,1,:2]+fc*r[:,2,:2]
    B=A.copy()
    shift=(centre*B[:,:2]).sum(axis=1)
    B[:,4]+=shift
    res,par=project(B,pos)
    return res,par,shift*par[-1]
def radial():
    rec=gaia('PARAMETERS_RVS_SINGLE')
    return btcb(col(rec,'obs_time_rv')),col(rec,'radial_velocity'),col(rec,'radial_velocity_error')
def mutual(x,retro=False):
    return np.rad2deg(np.arccos(basis(x[7],x[8])[-1]@basis(x[11],x[8]+x[12]+180*retro)[-1]))
def phase(x,t,step=0,retro=False):
    r=state(x,t,step,retro); d=r[:,1,:3]-r[:,0,:3]
    return np.arctan2(np.sum(d[:,0:2]*(r[:,1,3:5]-r[:,0,3:5]),axis=1)/np.linalg.norm(r[:,1,3:5]-r[:,0,3:5],axis=1),d[:,2])/(2*np.pi)
def seed_clock(x,step=0.,retro=False):
    x=x.copy();j=np.arange(0,215,10)
    t=1657.16+j*6.9702
    for _ in range(5):
        y=np.unwrap(phase(x,t,step,retro),period=1)*6.9702
        c=np.polyfit(j,y,1)
        x[:2]+=c[::-1]
        if abs(c[0])<.00001:break
    return x
if __name__=='__main__':
    import time
    al=scans(); print('AL',len(al[1]),rms(project(al[3],al[2])[0]),scan_search(al))
    g=rows(OUT/'inner.csv');t=col(g,'tc')
    for step in [0.,.22,.1]:
        x=seed_clock(SEED,step);ti=time.perf_counter()
        r=state(x,np.r_[t,al[1],4110.438,4140.625],step)
        print('step',step, time.perf_counter()-ti,x[:2],rms(astro(r[len(t):-2],al)[0]))
        print('inner',np.round(np.array(impact(r[:len(t)],x)),4))
        print('outer',np.round(np.array(impact(r[-2:],x,2)),4))

