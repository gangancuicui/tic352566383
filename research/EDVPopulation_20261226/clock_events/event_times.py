"""Clock-only remeasurement, conditional contact times, and independent TESSCut diagnostics."""
from original import *
from scipy.interpolate import interp1d
from scipy.optimize import brentq,minimize_scalar
def spacecraft_utc(s,target):
    d=frame(s)
    if not d['cut_target'][0]<target<d['cut_target'][-1]:raise ValueError('Outside sector')
    return Time(2457000.,np.interp(target,d['cut_target'],d['raw']),format='jd',scale='tdb').utc.isot
def fit_timing(t,y,mid,tpl,width,deg=2):
    d=t-mid
    dep,tau,s,p=px.fit_event(d,y,tpl,width,deg)
    use=np.isfinite(d+y)&(abs(d)<width+.19)
    z=d[use];f=y[use]/np.median(y[use][abs(z)>width+.01])
    X=np.c_[np.vander(z,deg+1,increasing=True),-tpl(z-tau)]
    r=f-X@p
    # Timing influence with baseline and depth projected out; wild signs for 30 min blocks.
    h=.00005;v=p[-1]*(tpl(z-tau+h)-tpl(z-tau-h))/(2*h)
    v-=X@np.linalg.lstsq(X,v,rcond=None)[0]
    influence=v*r/(v@v)
    idx=np.floor((z-z.min())*48).astype(int)
    blocks=np.bincount(idx,weights=influence)
    err=np.linalg.norm(blocks)*86400
    return dict(t=mid+tau,loss=dep,mad=s,block_scale_s=err,n=sum(use))
def geometry(v):
    # Spline the apparent relative vector, not the minimum or the occultation profile.
    grid=np.arange(-.51,.511,.0005);mids=np.array([q[1]for q in px.EVENTS])
    T=(mids[:,None]+grid).ravel();r=pr.state(v[:16],T)
    p=pr.apparent(r).reshape(len(mids),len(grid),3,3)/(v[15]*pr.RS)
    out=[]
    for i,(sec,m,label,w) in enumerate(px.EVENTS):
        b=int(label=='C_B101');rad=v[16] if b else 1.
        d=p[i,:,2,:]-p[i,:,b,:]
        f=CubicSpline(grid,d)
        def distance(x):return np.linalg.norm(f(x)[:2])
        u=minimize_scalar(distance,method='bounded',bounds=(-w,w),options={'xatol':1.e-10})
        if not u.success or u.fun>=rad+v[17]:raise ValueError(label)
        c=u.x
        times={}
        for name,lim in [('14',rad+v[17]),('23',abs(rad-v[17]))]:
            if u.fun>=lim:continue
            for j,(a,b0) in zip(name,[(-.51,c),(c,.51)]):
                times['T'+j]=m+brentq(lambda x:distance(x)-lim,a,b0)
        out.append(dict(event=label,s=sec,tmin=m+c,impact=u.fun,**times))
    return out
def onetimes():
    hist=readtab(O/'outer_history.csv')
    source=readtab(O/'outer_quality.csv')
    obs=[];fits_by=[];ct=[];emp=[]
    models={'native':v0,'revised':np.array(getj(D/'fit_all.json')['v'])}
    geom={label:geometry(v)for label,v in models.items()}
    for i,(s,mid,label,width) in enumerate(px.EVENTS):
        with fits.open(S/f's{s}.fits') as h:
            a=h[1].data
            t=a.TIME.astype(float); flux=a.SAP_FLUX.astype(float);flag=a.QUALITY.astype(int)
            tt=t+frame(s)['add']/86400
        tpl,ymax=px.template(mid)
        cmid=mid+shift(s,mid)/86400
        catalog=min(hist,key=lambda q:abs(float(q['btjd'])-mid))
        assert abs(float(catalog['btjd'])-mid)<1.e-4
        ga=geom['native'][i];gb=geom['revised'][i]
        for sel in ['all','good']:
            orig=next(q for q in source if q['event']==label and q['selection']==sel)
            m=(abs(t-mid)<width+.19)&np.isfinite(flux)&((flag==0) if sel=='good' else True)
            assert sum(m)==int(orig['n_fit'])
            if not m.any():
                obs.append(dict(event=label,sector=s,selection=sel,n=0));continue
            for degree in [1,2,3]:
                l=fit_timing(t[m],flux[m],mid,tpl,width,degree)
                r=fit_timing(tt[m],flux[m],cmid,tpl,width,degree)
                if l['n']!=r['n']:raise ValueError((s,degree,'window changed'))
                fits_by.append(dict(event=label,selection=sel,degree=degree,n=l['n'],raw=l['t'],target=r['t'],offset_s=(r['t']-l['t'])*86400,raw_loss=l['loss'],target_loss=r['loss'],block_scale_s=r['block_scale_s']))
                if degree!=2:continue
                if abs(l['t']-float(orig['btjd']))*86400>.01 or abs(l['loss']-float(orig['depth']))>1.e-6:raise ValueError(('source not reproduced',label))
                obs.append(dict(event=label,sector=s,selection=sel,n=l['n'],ncore=orig['n_core'],raw_btjd=l['t'],corrected_btjd=r['t'],raw_delta_s=shift(s,l['t']),fitted_delta_s=(r['t']-l['t'])*86400,
                       raw_depth=l['loss'],corrected_depth=r['loss'],block_scale_s=r['block_scale_s'],raw_pred_btjd=float(catalog['btjd']),model_btjd=gb['tmin'],
                       old_OC_min=(l['t']-float(catalog['btjd']))*1440,fixed_OC_min=(r['t']-float(catalog['btjd']))*1440,new_OC_min=(r['t']-gb['tmin'])*1440,
                       utc_geo=common.utc(r['t']).isot,utc_spacecraft=spacecraft_utc(s,r['t']),
                       tess_minus_earth_s=np.interp(l['t'],t,frame(s)['tess_minus_earth'][frame(s)['idx']])))
                if sel=='all':
                    for key in ['T1','T2','tmin','T3','T4']:
                        if key not in ga:continue
                        # Shift the continuous native model's contact times by the measured template delay.
                        # Native template is indexed by the nominal event mid from pixels.EVENTS.
                        old=ga[key]+l['t']-mid
                        corrected=old+shift(s,old)/86400
                        ct.append(dict(event=label,sector=s,point=key,old_template_btjd=old,add_s=shift(s,old),target_template_btjd=corrected,
                                 geo_utc=common.utc(corrected).isot,spacecraft_utc=spacecraft_utc(s,corrected),old_model_btjd=ga[key],new_model_btjd=gb.get(key,''),model_delta_s=(gb[key]-ga[key])*86400 if key in gb else '',
                                 archived_grid_btjd=catalog[{'T1':'start','T4':'end','tmin':'btjd'}[key]] if key in ('T1','T4','tmin') else ''))
        if s in [101,102] and label!='C_B101':
            # Repeat original free profile with exactly the same photometric samples.
            center={101:4110.439,102:4140.626}[s];wide=s==102
            native=light.empirical(s,center,'SAP_FLUX',.45,1,wide)
            rawcurve=light.curve
            def corrected_curve(sec,kind='SAP_FLUX',good=True):
                tt,yy,exp=rawcurve(sec,kind,good)
                return tt+shift(sec,tt)/86400,yy,exp
            light.curve=corrected_curve
            try:revised=light.empirical(s,center+shift(s,center)/86400,'SAP_FLUX',.45,1,wide)
            finally:light.curve=rawcurve
            if native['n']!=revised['n']:raise ValueError('Free-shape exposure membership')
            emp.append(dict(event=label,n=native['n'],tc_old=native['tc'],tc_new=revised['tc'],delta_s=(revised['tc']-native['tc'])*86400,formal_err_s=revised['err_min']*60,
                       depth_old=native['depth'],depth_new=revised['depth'],duration_old_h=native['duration_hr'],duration_new_h=revised['duration_hr']))
    store('centres.csv',obs);store('template_variants.csv',fits_by);store('contacts.csv',ct);store('empirical.csv',emp)
def cutflux():
    result=[];maps={}
    native_cut=px.cut
    def newcut(sec):
        fn,t,f,x,y=native_cut(sec)
        d=frame(sec);j=np.searchsorted(d['cut'],t)
        assert np.all(d['cut'][j]==t)
        return fn,d['cut_target'][j],f,x,y
    for mode in ['raw','target']:
        px.cut=newcut if mode=='target' else native_cut
        try:
            for sec,mid,lab,w in px.EVENTS:
                z,g,trace,diff=px.difference(sec,mid,lab,w)
                maps[mode,lab]=diff
                tm=common.col(trace,'dt_h')/24;f=common.col(trace,'flux');templ,dep=px.template(mid)
                rr=fit_timing(tm+mid,f,mid,templ,w)
                result.append(dict(clock=mode,event=lab,n=z['n'],depth_fixed=z['depth'],centroid_px=z['offset'],mid=rr['t'],free_depth=rr['loss'],block_scale_s=rr['block_scale_s']))
        finally:px.cut=native_cut
    stats=[]
    for mode in ['raw','target']:
        large=maps[mode,'C_A101'];shallow=maps[mode,'C_B101']
        y,x=np.indices(large.shape);A=np.c_[np.ones(x.size),x.ravel(),y.ravel()]
        def clean(z):return z.ravel()-A@np.linalg.lstsq(A,z.ravel(),rcond=None)[0]
        u=clean(large);v=clean(shallow)
        stats.append(dict(clock=mode,correlation=np.corrcoef(large.ravel(),shallow.ravel())[0,1],spatial_corr=v@u/(np.linalg.norm(v)*np.linalg.norm(u))))
    store('cutout_clock.csv',result);store('cutout_corr.csv',stats)
if __name__=='__main__':onetimes();cutflux()

