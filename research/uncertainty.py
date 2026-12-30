"""Local Gauss-Newton draws corrected for period curvature; not a global posterior."""
from predict import *
from concurrent.futures import ProcessPoolExecutor
epochs=np.array([726.631779,1290.465348,3868.26,4029.559107,4029.614628,4108.94,4271.35383])
def anchors(v):
 x=v[:16];r=state(x,np.array([1657.15954,3148.80605,4110.43852,4140.62553]))
 return np.r_[impact(r[:2],x)[0],impact(r[2:],x,2)[0]]
def draw(job):
 i,v,J,t0,delta=job
 aim=t0+J@delta
 u=v+delta
 idx=[0,1,5,9]
 for _ in range(8):
  difference=aim-anchors(u)
  shift=np.linalg.lstsq(J[:,idx],difference,rcond=None)[0]
  u[idx]+=shift
  if np.linalg.norm(J[:,idx]@shift)*1440<.002:break
 x=u[:16];a=anchors(u)
 r=state(x,epochs);l,kind=assigned(u,r)
 p,t,b,s=pole(u,years=25,step=.14)
 rr=apparent(r)
 return dict(draw=i,**params(u),period=p,adjust_min=max(abs(a-aim))*1440,**{f'epoch{j}':q for j,q in enumerate(l)},**{'x'+str(j):w for j,w in enumerate(u)})
if __name__=='__main__':
 v=solution();cov=np.array(read('photo_main.json')['cov']);h=2.e-5
 J=np.stack([(anchors(v+d)-anchors(v-d))/(2*h) for d in np.diag(h*SCALE)],axis=1)/SCALE
 np.linalg.cholesky(cov)
 a=anchors(v);rng=np.random.default_rng(352566383)
 with ProcessPoolExecutor(4) as pool:
  rr=list(pool.map(draw,[(j,v,J,a,d) for j,d in enumerate(rng.normal(size=(128,len(v)))@np.linalg.cholesky(cov).T)]))
 write('draws.csv',rr)
 q=[]
 for k in list(rr[0])[1:]:
  if k.startswith('x'):continue
  w=col(rr,k);r=dict(quantity=k,p16=np.percentile(w,16),p50=np.median(w),p84=np.percentile(w,84),mean=w.mean(),sd=w.std(),above0=sum(w>0),n=len(w))
  q.append(r);print(k,np.round(list(r.values())[1:6],6),sum(w>0),flush=True)
 write('intervals.csv',q)

