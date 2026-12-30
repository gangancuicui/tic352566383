"""Recompute the main branches with IAS15. No ground-based flux enters this fit."""
from solve import *
from concurrent.futures import ProcessPoolExecutor
def take(r):return np.array([float(r[k])for k in NAMES])
def task(job):
 i,label,kw=job
 x=take(rows(OUT/'search.csv')[i])
 if kw.get('retro'): pass
 y,c,J=fit(x,0,stop=22,**kw)
 z=calc(y,0,full=True,**kw)
 cov=np.linalg.pinv(J.T@J)*np.outer(STEP,STEP)
 z.update(x=y,cov=cov,label=label,settings=kw)
 save('fit_'+label+'.json',z)
 pred=impact(state(y,[4029.5591],0,kw.get('retro',False)),y,2)
 a=summary(label,y,0,**kw);a.update(prior_dt_h=pred[0][0]*24,prior_b=pred[1][0],prior_d=np.hypot(pred[1][0],pred[0][0]*pred[2][0]))
 print(label,'Dec control d',a['prior_d'],flush=True)
 return a
if __name__=='__main__':
 jobs=[(i,'s'+str(i),{})for i in range(8)]+[(0,'dark',dict(fc=0.)),(0,'bright',dict(fc=.065)),(0,'noouter',dict(outer=False)),(0,'weakAL',dict(weight=1.6)),(0,'flip',dict(flip=True)),(8,'retro',dict(retro=True))]
 with ProcessPoolExecutor(5) as p:rr=list(p.map(task,jobs))
 write('branches.csv',rr)
