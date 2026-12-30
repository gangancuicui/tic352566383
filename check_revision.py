"""Run with the two companion ZIPs unpacked in the same directory."""
from pathlib import Path
import os, csv, math, sys
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.optimize import minimize_scalar
base=Path(__file__).resolve().parent
a=base/'research/EDVPopulation_20261226'
c=a/'clock_events'
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))
def col(r,k):return np.array([float(i[k]) for i in r])
def eq(x,y,tol=1.e-6):
    if not np.allclose(x,y,atol=tol,rtol=0):raise ValueError((x,y))
def mad(x):return 1.4826*np.median(np.abs(x-np.median(x)))
def rms(x):return np.sqrt(np.mean(np.square(x)))
def design(t,A,f):
    arg=np.outer(np.atleast_1d(f)*2*np.pi,t-t[0])
    y=np.concatenate([np.cos(arg)[...,None]*A[:,:2],np.sin(arg)[...,None]*A[:,:2]],axis=-1)
    return y
def calc(t,A,pos,freq,block,nsim,rng):
    Q=np.linalg.qr(A)[0];d=pos-Q@(Q.T@pos)
    # Wild sign randomisation by consecutive visits. Same times, scan angles and residual magnitudes.
    cl=np.r_[0,(np.diff(t)>block).cumsum()];nv=cl.max()+1
    Y=np.column_stack((d,(rng.choice([-1.,1.],(nsim,nv))[:,cl]*d).T))
    Y-=Q@(Q.T@Y);norm=np.sum(Y**2,axis=0);best=np.zeros(nsim+1)
    power=[]
    for j in range(0,len(freq),160):
        X=design(t,A,freq[j:j+160])
        X-=Q@(Q.T@X)
        U=np.linalg.qr(X)[0]
        yy=(U.transpose(0,2,1).reshape(-1,len(t))@Y).reshape(len(X),4,len(best))
        r2=np.sum(yy*yy,axis=1)/norm
        best=np.maximum(best,r2.max(axis=0));power.extend(r2[:,0])
    return np.array(power),best,nv

def fold(tm,A,pos,keep,lo,hi):
    tr=np.where(keep)[0];te=~keep
    a=A[tr];y=pos[tr];r=y-a@np.linalg.lstsq(a,y,rcond=None)[0]
    keep0=abs(r-np.median(r))<=8*mad(r);tr=tr[keep0]
    a=A[tr];y=pos[tr];t=tm[tr];Q=np.linalg.qr(a)[0]
    d=y-Q@(Q.T@y)
    freq=np.linspace(1./hi,1./lo,6001)
    def err(z):
        X=np.c_[a,design(t,a,z)[0]]
        res=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
        return res@res
    pw=[]
    for j in range(0,len(freq),250):
        Z=design(t,a,freq[j:j+250]);Z-=Q@(Q.T@Z)
        U=np.linalg.qr(Z)[0]
        pw.extend(np.sum((d@U)**2,axis=1))
    i=int(np.argmax(pw))
    opt=minimize_scalar(err,bounds=(freq[max(0,i-1)],freq[min(i+1,len(freq)-1)]),method='bounded',options={'xatol':1.e-12})
    sse=[]
    for x in [A,np.c_[A,design(tm,A,opt.x)[0]]]:
        res=pos[te]-x[te]@np.linalg.lstsq(x[tr],y,rcond=None)[0]
        sse.append(res@res)
    return dict(n_train=len(a),n_test=int(te.sum()),first=float(tm[te].min()),last=float(tm[te].max()),period=1./opt.x,base_sse=sse[0],orbit_sse=sse[1],rmse_ratio=np.sqrt(sse[1]/sse[0]))

head=rows(a/'summary.csv')[0]
tic=head['tic']
g=rows(a/(tic+'_al.csv'))
tm=col(g,'btjd')
ang=np.deg2rad(col(g,'angle'))
e,n=np.sin(ang),np.cos(ang)
yr=col(g,'tcb')/365.25-7.5
A=np.stack([e,n,e*yr,n*yr,col(g,'parallax')],axis=1)
pos=col(g,'pos')
for method in ['calendar','visits']:
    if method=='calendar':groups=np.floor((tm-tm[0])/(np.ptp(tm)+.00001)*3).astype(int)
    else:groups=np.r_[0,np.cumsum(np.diff(tm)>5)]%3
    ref=[r for r in rows(a/'holdout.csv') if r['split']==method]
    eq(len(ref),3)
    tests=[fold(tm,A,pos,groups!=i,10,700) for i in range(3)]
    for r,b in zip(ref,tests):
        for k in ['period','base_sse','orbit_sse','rmse_ratio']:eq(b[k],float(r[k]),.0001)
    ratio=math.sqrt(sum(b['orbit_sse']for b in tests)/sum(b['base_sse']for b in tests))
    eq(ratio,float(head[method+'_ratio']),.0001)
    print(tic,method,'pooled RMSE reduction %.1f%%'%(100*(1-ratio)))
if '--randomize' in sys.argv:
    freq=np.linspace(1/700,1/10,3300)
    for j,gap in enumerate([.75,5.]):
        pw,best,nv=calc(tm,A,pos,freq,gap,4999,np.random.default_rng(int(tic)+46001+j))
        prob=(1+sum(best[1:]>=best[0]))/5000
        eq(prob,float(head[['p075','p5'][j]]))
        eq(pw,np.load(a/(tic+'_power.npz'))['power'])
        print('Full frequency scan and grouped randomization',gap,prob)
if tic=='201634173':
    q=rows(c/'events.csv')
    sec=col(q,'sector').astype(int)
    k=col(q,'k')
    times=col(q,'corrected_btjd')
    shift=(times-col(q,'original_btjd'))*86400
    eq(shift,col(q,'shift_s'))
    epoch=1794.835251+6.95712444*k/2.
    y=(times-epoch)*1440.
    def compare(p):
        phase=2*np.pi*epoch/p
        X=np.c_[np.ones(len(k)),k,np.cos(phase),np.sin(phase),np.cos(2*phase),np.sin(2*phase)]
        delta=np.zeros(len(k))
        for i in np.unique(sec):
            test=sec==i
            delta[test]=y[test]-X[test]@np.linalg.lstsq(X[~test],y[~test],rcond=None)[0]
        return delta
    for r in rows(c/'harmonic_period.csv'):
        eq(rms(compare(float(r['period_d']))),float(r['cv_all_jpl_min']),1e-5)
    two=compare(166.518893639)
    orbit=col(q,'new_heldout_min')
    eq(rms(two),1.1143144,1.e-5)
    eq(rms(orbit),4.7667412,1.e-5)
    eq(rms((times-col(q,'refit_prediction_btjd'))*1440),.4545967,1e-5)
    print('S85 shifts (s)',shift[-2:],'two-harmonic / orbit withheld rms (min)',rms(two),rms(orbit))
    if '--plot' in sys.argv:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        matplotlib.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
        fig,axs=plt.subplots(1,2,figsize=(8.1,3.15),layout='constrained')
        for ax in axs:ax.grid(axis='y',alpha=.22);ax.set_axisbelow(True)
        for j,(key,cor,lab) in enumerate([('original','#ac542d','QLP'),('all_jpl','#006e73','Corrected')]):
            f=[r for r in rows(c/'sector_cv.csv') if r['clock']==key and r['method']=='two']
            axs[0].bar(np.arange(5)+.18*(2*j-1),col(f,'test_rms_min'),.36,color=cor,label=lab)
        axs[0].set(xticks=range(5),xticklabels=[str(i)for i in np.unique(sec)],xlabel='Withheld TESS sector',ylabel='Prediction RMS (min)',title='Two harmonics at the catalog period')
        axs[0].legend(frameon=False)
        sweep=rows(c/'harmonic_period.csv')
        axs[1].plot(col(sweep,'shift_catalogue_se'),col(sweep,'cv_all_jpl_min'),'o-',color='#006e73',label='Two harmonics')
        axs[1].axhline(rms(orbit),color='#ac542d',ls='--',label='Three-body refit')
        axs[1].set(xlabel='Period offset (catalog standard errors)',ylabel='Pooled prediction RMS (min)',title='Sensitivity to the assumed period')
        axs[1].legend(frameon=False,fontsize=8)
        fig.savefig('sensitivity.pdf',metadata={'CreationDate':None})
else:
    q=[r for r in rows(c/'centres.csv')if r['selection']=='all']
    eq(len(q),4)
    for x in q:
        t=float(x['corrected_btjd'])
        eq((t-float(x['raw_btjd']))*86400,float(x['fitted_delta_s']))
        eq((t-float(x['model_btjd']))*1440,float(x['new_OC_min']))
        print(x['event'],'shift (s) %.2f  O-C (min) %.2f'%(float(x['fitted_delta_s']),float(x['new_OC_min'])))
    for cl,k,expected in [('raw','raw_btjd',151.84),('target','corrected_btjd',2.25)]:
        x=next(i for i in rows(c/'cutout_clock.csv')if i['event']=='C_A101' and i['clock']==cl)
        eq(abs(float(x['mid'])-float(q[2][k]))*86400,expected,.006)
    h=[float(x['tangent_model_minus_data_min'])for x in rows(c/'holdout.csv')if x['comparison']=='new_model_new_centre']
    eq(h,[-67.35,159.41],.006)
    print('Outer holdouts (min)',h)
print('PASS')

