"""Reproduce the central results for TIC 352566383 using the two public ZIPs."""
import os
for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
import argparse, hashlib, subprocess, sys
import numpy as np
import solve, photofit as pf
from predict import (rows, col, OUT, ROOT, read, rms, params, pole, mean_periods,
                     assigned, state, solution, astro, impact, RS, apparent)

def check(test, msg):
    if not test:
        raise ValueError(msg)

def close(value, expected, tolerance=1e-7):
    np.testing.assert_allclose(value, expected, rtol=0, atol=tolerance)

def table(key):
    return rows(OUT/(key+'.csv'))

def integrity():
    for section in ['code','tables']:
        for line in (ROOT.parent/(section+'.sha256')).read_text(encoding='utf8').splitlines():
            digest, name=line.split('  ',1)
            f=(ROOT.parent/name).resolve()
            check(f.is_relative_to(ROOT.parent),'invalid path')
            check(hashlib.sha256(f.read_bytes()).hexdigest()==digest,name)
    for row in table('dictionary'):
        tab=rows(OUT/row['file'])
        check(len(tab)==int(row['rows']) and list(tab[0])==row['columns'].split(' | '), row['file'])
    print('File hashes and all table dimensions verified.',flush=True)

def restore():
    """Use the same numerical functions as the raw-data fit with reduced input arrays."""
    ast=table('astrometry')
    yr=col(ast,'pm_year')
    theta=np.deg2rad(col(ast,'angle'))
    e,n=np.sin(theta),np.cos(theta)
    al=(ast,col(ast,'btjd'),col(ast,'al'),np.c_[e,n,e*yr,n*yr,col(ast,'plx_factor')])
    vel=table('velocity')
    rv=tuple(col(vel,k) for k in ['btjd','rv','sigma'])
    miss=[a for a in table('coverage') if int(a['sector'])>=94 and float(a['box_fraction'])>=.94 and a['overlap']=='0']
    a,b=table('inner'),table('secondary')
    dat=table('photofit')
    j=col(dat,'sequence',int)
    t=col(a+b+table('tess_events')[-2:],'tc')[j]
    dt=col(dat,'offset_days')
    close(t+dt,col(dat,'btjd'),2e-10)
    bins=(j,col(dat,'sector',int),t,dt,col(dat,'width_days'),col(dat,'loss'),col(dat,'error'))
    inputs=(a,b,al,rv,miss)
    check((len(a),len(b),len(ast),len(vel),len(miss),len(j),len(set(j)))==(11,11,89,56,11,668,24),'fit inputs')
    solve.inputs=pf.inputs=lambda:inputs
    pf.phot=lambda:bins
    return inputs,bins

def verify():
    integrity()
    (a,b,al,rv,miss),(j,s,t,dt,ew,y,se)=restore()
    v=solution()
    x=v[:16]
    ref=read('reference.json')
    for key,val in params(v).items():
        close(val,ref[key])
    close(mean_periods(x),[ref['mean_pin'],ref['mean_pout']],1e-5)
    close(pole(v)[0],ref['pole_period'],2e-5)
    result=pf.evalfit(v,detail=True)
    close(result['pred'],col(table('photofit'),'model'),3e-7)
    close(sum(result['terms']),read('photo_main.json')['score'],.01)
    close(-astro(state(x,al[1]),al,.025)[0],col(al[0],'residual'),3e-6)
    close(-state(x,rv[0])[:,0,5]*149597870.7/86400+result['gamma'],col(table('velocity'),'predicted'),5e-5)
    times=(t+dt)[:,None]+ew[:,None]*pf.X/2
    raw,kind=assigned(v,state(x,times.ravel()))
    full=(raw.reshape(times.shape)@(pf.WQ/2))*np.array(result['sc'])[np.searchsorted(np.unique(s),s)]
    close(np.max(abs(full-result['pred']))*1000,.190,.003)
    ti=col(a,'tc')
    k=col(a,'k')
    lin=rms(ti-np.polyval(np.polyfit(k,ti,1),k))*1440
    dyn=rms(impact(state(x,ti),x)[0])*1440
    close([lin,dyn],[21.69665,.63449],.0002)
    print('Primary timing rms, linear / dynamical (min): %.4f / %.4f'%(lin,dyn))
    print('AL rms %.5f mas, RV rms %.4f km/s, flux score across all blocks %.4f'%(result['alrms'],result['rvrms'],sum(result['terms'])))
    print('Inclination %.5f deg, pole period %.5f yr'%(params(v)['mutual'],ref['pole_period']))
    z=table('catalog_events')
    y,labels=assigned(v,state(x,col(z,'btjd')))
    close(y*1000,col(z,'model_ppt'),.003)
    check(list(labels)==[r['identification'] for r in z],'event identification')
    r=next(p for p in z if p['line']=='4817')
    close((ti[k==212][0]-float(r['btjd']))*1440,2.20116,.0001)
    check(r['identification']=='BonA','cycle 212')
    from pixels import fit_event,template,EVENTS
    for sector,mid,label,width in EVENTS:
        curve=[a for a in table('outer_curves') if a['event']==label]
        tt=col(curve,'btjd')-mid
        template_fn,_=template(mid)
        for row in [p for p in table('outer_quality') if p['event']==label]:
            sel=col(curve,'quality',int)==0 if row['selection']=='good' else np.ones(len(tt),bool)
            check(sel.sum()==int(row['n_fit']),'quality cut')
            if not sel.any():
                check(not row['depth'] and label=='C_A94','flagged window')
                continue
            dep,shift,_,_=fit_event(tt[sel],col(curve,'SAP')[sel],template_fn,width,2)
            close(dep,float(row['depth']),2e-6)
            close(mid+shift,float(row['btjd']),1e-5)
    controls=table('spatial_controls')
    close(float(controls[0]['correlation']),.952981,.00001)
    check(len(controls)==294 and max(col(controls[1:],'depth'))<.002,'pixel controls')
    check((col(table('time_controls'),'depth')>float(controls[0]['sap'])).sum()==1,'SAP controls')
    sky=table('spx_photometry')
    check(len(sky)==615 and sum(col(sky,'strict'))==501,'SPHEREx')
    for key,lim in [('dAB',1+v[16]),('dAC',1+v[17]),('dBC',v[16]+v[17])]:
        check(min(col(sky,key))>lim,key)
    visits=[a for a in table('visits') if a['source']=='AS' and a['kind']=='ConA']
    check(len(visits)==5 and len(set(col(visits,'year')))==4,'ASAS-SN')
    close(assigned(v,state(x,col(visits,'btjd')))[0],col(visits,'pred'),4e-6)
    for r in table('same_type'):
        if r['data']!='all':
            continue
        q=[a for a in table('year_holdout') if a['secondary']==r['secondary']]
        res=col(q,r['model'])-col(q,'loss')
        close(np.sqrt(np.average(res**2,weights=col(q,'weight'))),float(r['rms']))
    check(len(table('draws'))==128 and len(table('whfast_0.16'))==10001,'dynamics')
    print('Checked 3340 exposure nodes, catalog matches, quality masks and supporting archive comparisons.',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refit',action='store_true',help='repeat the reference fit from the s0 summary solution')
    parser.add_argument('--figures',action='store_true',help='rebuild the seven figures')
    args=parser.parse_args()
    verify()
    if args.refit:
        replay=pf.run(('replay','s0',{}))
        ref=read('photo_main.json')
        check(replay['success'],'local convergence')
        close(replay['score'],ref['score'],.05)
        close(replay['mut'],ref['mut'],.01)
        close(rms(replay['dt']),rms(ref['dt']),.01)
        print('Local fit recovered the reference branch.',flush=True)
    if args.figures:
        folder=ROOT/'submission'
        folder.mkdir(exist_ok=True)
        env=dict(os.environ,MPLCONFIGDIR=str(ROOT.parent/'.mplcache'))
        subprocess.run([sys.executable,'-B','figures.py'],cwd=ROOT,env=env,check=True)
        for stem in 'overview clocks outer localization survey tests archives'.split():
            check((folder/(stem+'.pdf')).stat().st_size>2000,stem)
        print('Seven figure PDFs and PNGs regenerated.')
