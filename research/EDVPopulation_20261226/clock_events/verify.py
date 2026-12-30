"""Independent input and read-back checks for the TIC 352566383 timing audit."""
from original import *
from collections import Counter

def inputs():
    files=[S/f's{n}.fits' for n in SEC]+[path(n)for n in SEC]+[P]
    files+=[R/(n+'.py') for n in ['common','light','orbit','solve','photofit','predict','pixels','controls']]
    files+=[S/('EPOCH_'+n+'.dat')for n in ['ASTROMETRY','PARAMETERS_RVS_SINGLE']]
    files+=[O/(n+'.json')for n in ['photo_main','photo_omit101','photo_omit102','reference']]
    files+=[O/(n+'.csv') for n in ['inner','secondary','intervals','photofit','coverage','outer_history','outer_quality','tess_events','visits','spatial_controls','time_controls','catalog_events']]
    files+=[R/'submission/main.tex']
    return [dict(path=p.relative_to(R.parents[1]).as_posix(),bytes=str(p.stat().st_size),sha256=digest(p)) for p in files]

def provenance():
    rows=inputs()
    if (D/'inputs.csv').exists():
        check=readtab(D/'inputs.csv')
        if rows!=check:raise ValueError('Input manifest changed. Inspect differences before rebuilding.')
    else:store('inputs.csv',rows)
    return len(rows)

def bins():
    j,s,t,dt,e,y,sig=rawphot()
    pred=pf.evalfit(v0,detail=True)['pred'];orig=readtab(O/'photofit.csv')
    assert len(j)==len(orig)==668
    for key,x in [('sequence',j),('sector',s),('btjd',t+dt),('seconds',e*86400),('loss',y),('error',sig),('model',pred)]:
        np.testing.assert_allclose(pr.col(orig,key),x,rtol=0,atol=1.e-9)
    score0=score(v0)['score']
    assert abs(score0-getj(O/'photo_main.json')['score'])<1.e-6
    b=readtab(D/'bins.csv')
    np.testing.assert_allclose(t+dt,pr.col(b,'btjd'),atol=1.e-11,rtol=0)
    # Reconstruct the constituent point sets, then compare the binned correction with the
    # correction of the mean time. Also check the exposure-span error of leaving widths alone.
    primary,secondary,al,rv,no=pf.inputs()
    assert len(primary)==len(secondary)==len(no)==11 and len(al[1])==89 and len(rv[0])==56
    delta=[];span=[];points=0
    for event,r in enumerate(primary+secondary+readtab(O/'tess_events.csv')[-2:]):
        sec=int(r['sector']);tc=float(r['tc'])
        times,_,exp,_=pf.measured(sec,tc,'SAP_FLUX',.45,1,event==23)
        group=np.rint(times/max(exp,.008)).astype(int)
        for k in np.unique(group):
            u=times[group==k]
            if abs(u.mean())>(.235 if event==23 else .14):continue
            i=len(delta)
            assert j[i]==event and abs(dt[i]-u.mean())<1.e-11
            points+=len(u)
            dc=shift(sec,tc+u)
            delta.append(dc.mean()-float(b[i]['offset_s']))
            span.append(np.ptp(dc))
    assert len(delta)==668
    return dict(bins=len(delta),exposures=points,original_score=score0,max_original_prediction_error=max(abs(pr.col(orig,'model')-pred)),
            max_bin_shift_error_s=max(abs(np.array(delta))),max_within_bin_spread_s=max(span),max_original_anchor_rounding_s=max(abs(t-np.concatenate(rawframes()[:3])[j]))*86400)

def report():
    n=provenance();m=bins()
    if basis=='tess':
        refs=readtab(D/'reference_check.csv')
        assert [q['sector'] for q in refs]==['13','27']
        for q in refs:
            p=(R.parents[1]/q['ref']).resolve()
            if not p.is_relative_to(R.parents[1]/'EDVPopulation/data/follow') or digest(p)!=q['sha256']:raise ValueError('Camera reference changed')
        assert max(abs(pr.col(refs,'median_s')-[.54,-.50]))<1.e-6
    eph=getj(D/'ephemeris.json')
    assert eph['basis']==basis and eph['sha256']==digest(P)
    sectors=readtab(D/'sectors.csv')
    assert [int(q['sector']) for q in sectors]==SEC and all(q['basis']==basis for q in sectors)
    good=sum(int(q['good']) for q in sectors)
    count=sum(int(q['matched']) for q in sectors)
    assert good==49026 and count==59659
    for sec in SEC:
        z=frame(sec)
        np.testing.assert_array_equal(z['ffi'][z['idx']],z['cad'])
        np.testing.assert_allclose((z['cut_target'][z['idx']]-z['qlp'])*86400,z['add'],atol=2.e-7,rtol=0)
    extra=readtab(D/'only_cut.csv')
    assert len(extra)==62 and {q['sector'] for q in extra}=={'102'}
    assert [int(q['cut_row']) for q in extra]==list(range(5214,5276))
    assert [int(q['ffi_index']) for q in extra]==list(range(1257853,1257915))
    assert Counter(q['cut_flag'] for q in extra)=={'0':57,'2048':5}
    assert max(pr.col(extra,'btjd_target'))<min(float(q['target_template_btjd']) for q in readtab(D/'contacts.csv') if q['event']=='A_C102')
    for key in ['all','late','aligned','all_omit101','all_omit102']:
        fit=getj(D/f'fit_{key}.json')
        assert fit['success'] and len(fit['v'])==20 and len(fit['pred'])==668
        shifted(key.split('_')[0])
        v=np.array(fit['v']);live=pf.evalfit(v,detail=True,**fit['settings'])
        np.testing.assert_allclose(live['pred'],fit['pred'],atol=1.e-9,rtol=0)
        assert abs(sum(live['terms'])-fit['score'])<1.e-6
    rows=readtab(D/'centres.csv');contacts=readtab(D/'contacts.csv')
    assert len(rows)==8 and len(contacts)==16
    assert next(u for u in rows if u['event']=='C_A94' and u['selection']=='good')['n']=='0'
    for q in [x for x in rows if x['selection']=='all']:
        key=q['event'];t=float(q['corrected_btjd'])
        c=[u for u in contacts if u['event']==key]
        assert c[0]['point']=='T1' and c[-1]['point']=='T4'
        assert np.all(np.diff(pr.col(c,'target_template_btjd'))>0)
        assert float(c[0]['target_template_btjd'])<t<float(c[-1]['target_template_btjd'])
        assert abs((t-float(q['raw_btjd']))*86400-float(q['fitted_delta_s']))<1.e-4
        assert abs((t-float(q['model_btjd']))*1440-float(q['new_OC_min']))<1.e-7
    assert len(readtab(D/'event_samples.csv'))==sum(int(q['n']) for q in rows if q['selection']=='all')
    for mode in ['raw','all','refit']:
        assert len(readtab(D/f'spatial_{mode}.csv'))==294 and len(readtab(D/f'temporal_{mode}.csv'))==1152
    cover=readtab(D/'nondetection.csv')
    assert {(q['sector'],q['k'])for q in cover if q['mode']=='all' and q['included']=='1'}=={(q['sector'],q['k'])for q in cover if q['mode']=='raw' and q['included']=='1'}
    checks=readtab(D/'direct_check.csv')
    assert max(pr.col(checks,'max_ppt'))<.2
    assert len(readtab(D/'holdout.csv'))==6
    cat=[q for q in readtab(D/'catalog_check.csv') if q['line']=='4817']
    assert len(cat)==3 and all(q['cycle']=='212' and q['classification']=='BonA' for q in cat)
    assert len(readtab(D/'external_visits.csv'))==278
    assert (D/'clock_events.pdf').read_bytes().startswith(b'%PDF') and (D/'clock_events.png').read_bytes()[:4]==b'\x89PNG'
    import astropy,scipy,rebound,matplotlib
    data=dict(basis=basis,inputs=n,matched=count,quality_zero=good,ffi_only=len(extra),models_verified=5,**m,
           software=dict(python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__,rebound=rebound.__version__,matplotlib=matplotlib.__version__))
    print(json.dumps(data,ensure_ascii=False,indent=2))
    savej('checks.json',data)
if __name__=='__main__':
    if sys.argv[1:]==['--inputs']:provenance()
    elif len(sys.argv)==1:report()
    else:raise SystemExit('Use verify.py [--inputs]')
