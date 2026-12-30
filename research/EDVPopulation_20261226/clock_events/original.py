"""Load original author scripts as read-only code. Bind their writing entry points only to this audit directory."""
from audit_clock import *
import types
def import_author(name):
    if name in sys.modules:raise RuntimeError('Use a fresh interpreter for '+name)
    p=R/(name+'.py'); mod=types.ModuleType(name);mod.__file__=str(p)
    text=p.read_text('utf8')
    if name=='common':
        if text.count('OUT.mkdir(exist_ok=True)')!=1:raise ValueError('Unexpected original I/O setup')
        text=text.replace('OUT.mkdir(exist_ok=True)','assert OUT.is_dir()')
    sys.modules[name]=mod
    exec(compile(text,str(p),'exec'),mod.__dict__)
    mod.write=store;mod.save=savej
    return mod
common,light,orbit,solve,pf,pr,px=[import_author(k) for k in ['common','light','orbit','solve','photofit','predict','pixels']]
v0=np.array(getj(O/'photo_main.json')['v'])
rawphot=pf.phot
rawframes=pf.frames
def shifted(mode):
    """Change only the times of the original 668 bins, not weights, detrending or cadence membership."""
    if mode not in ['native','late','all','outer','aligned']:raise ValueError(mode)
    j,s,t,dt,e,y,sig=rawphot()
    correction=np.zeros_like(dt)
    if mode!='native':
        for sec in np.unique(s):
            if mode=='late' and sec<100:continue
            if mode=='outer' and sec!=101:continue
            m=s==sec
            correction[m]=shift(int(sec),t[m]+dt[m])/86400
    # The original integrator uses rounded reference times only at the two outer events.
    # Kept unchanged for clock-only comparisons. Optional mode restores full bin-centre precision.
    if mode=='aligned':
        f=np.concatenate(rawframes()[:3])
        correction+=t-f[j]
    ret=(j,s,t,dt+correction,e,y,sig)
    pf.phot=lambda:ret
    return correction*86400
def run_local(mode,hold=0):
    shifted(mode)
    label=mode+('_omit'+str(hold) if hold else '')
    fn='fit_'+label+'.json'
    pf.save=lambda _,z:savej(fn,z)
    seed='photo_omit'+str(hold) if hold else 'photo_main'
    kwargs={'hold':hold} if hold else {}
    ret=pf.run(('main' if not hold else label,seed,kwargs))
    if not ret['success']:raise ValueError('No local convergence '+label)
    return ret
def score(v):
    d=pf.evalfit(v,detail=True)
    return dict(score=sum(d['terms']),phot=d['terms'][0],mutual=d['mut'],rv_rms=d['rvrms'],al_rms=d['alrms'],
     rms_pri_ppt=d['rmsppt'][0],rms_sec_ppt=d['rmsppt'][1],rms101_ppt=d['rmsppt'][2],rms102_ppt=d['rmsppt'][3],
     primary_old_anchor_min=pf.rms(d['dt']),secondary_old_anchor_min=pf.rms(d['ds']),**{'scale'+str(j):v for j,v in zip([13,27,67,101,102],d['sc'])})
def run():
    if np.max(np.abs(pf.evalfit(v0,detail=True)['pred']-np.array(getj(O/'photo_main.json')['pred'])))>1.e-9:raise ValueError('Unreproduced original prediction')
    raw=score(v0)
    if abs(raw['score']-getj(O/'photo_main.json')['score'])>1.e-6:raise ValueError('Unreproduced original score')
    j,s,t,dt,e,y,sig=rawphot();dc=shifted('all')
    store('bins.csv',(dict(j=int(m),s=int(sec),btjd=a+b,offset_s=d,corrected=a+b+d/86400,loss=dep,sigma=err,span_s=expo*86400) for m,sec,a,b,d,dep,err,expo in zip(j,s,t,dt,dc,y,sig,e)))
    for mode,hold in [('all',0),('late',0),('aligned',0),('all',101),('all',102)]:
        run_local(mode,hold)
if __name__=='__main__':run()

