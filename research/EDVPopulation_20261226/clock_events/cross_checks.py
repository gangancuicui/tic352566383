"""Sensitivity to template shape, nondetection windows, and S101 pixel control definition."""
from event_times import *
def templates():
    v=np.array(getj(D/'fit_all.json')['v']); revised=geometry(v)
    tt=[];curves=[]
    for j,(s,mid,label,width) in enumerate(px.EVENTS):
        d=frame(s);z=fits.getdata(S/f's{s}.fits',1)
        n=revised[j]['tmin'];grid=np.arange(-.52,.521,.001)
        flux,kind=pr.assigned(v,pr.state(v[:16],n+grid));tpl=interp1d(grid,flux/flux.max(),bounds_error=False,fill_value=0.)
        m=(abs(d['qlp']-mid)<width+.19)&np.isfinite(z.SAP_FLUX)
        t=d['qlp'][m]+d['add'][m]/86400
        y=z.SAP_FLUX[m].astype(float)
        # Same exposures as the published all-SAP sample. Fit the updated template on that fixed support.
        h=t-n
        def fun(delay,info=False):
            X=np.c_[np.ones(len(t)),h,h*h,-tpl(h-delay)]
            b=np.linalg.lstsq(X,y,rcond=None)[0];p=X@b
            return (b,p) if info else np.sum((y-p)**2)
        sol=minimize_scalar(fun,method='bounded',bounds=(-.04,.04),options={'xatol':1.e-10})
        if not sol.success:raise ValueError(label)
        b,p=fun(sol.x,True)
        row=next(r for r in readtab(D/'centres.csv') if r['event']==label and r['selection']=='all')
        tt.append(dict(event=label,n=sum(m),old_shape=float(row['corrected_btjd']),new_shape=n+sol.x,shape_shift_s=(n+sol.x-float(row['corrected_btjd']))*86400,
                    target_data_minus_refitted_min=sol.x*1440,depth=b[-1]/b[0],template_max=flux.max()))
        base=np.polyval(b[2::-1],h)
        for k,ii in enumerate(np.flatnonzero(m)):
            curves.append(dict(event=label,sector=s,cadence=d['cad'][ii],quality=d['flag'][ii],qlp=d['qlp'][ii],add_s=d['add'][ii],target=t[k],time_from_model_h=h[k]*24,
                           loss=1-y[k]/base[k],template=1-p[k]/base[k]))
    store('new_template.csv',tt);store('event_samples.csv',curves)
def coverage():
    old=readtab(O/'coverage.csv');out=[]
    for r in old:
        s=int(r['sector'])
        if s<94:continue
        t,y,exp=light.curve(s)
        for mode in ['raw','all']:
            u=t if mode=='raw' else t+shift(s,t)/86400
            mid=float(r['btjd'])
            m=abs(u-mid)<.21;b=(abs(u-mid)>.25)&(abs(u-mid)<.50)
            q=np.arange(mid-.15,mid+.151,.006)
            z=np.polyfit(u[b]-mid,y[b],1) if b.sum()>4 else None
            L=[1-np.median(y[abs(u-c)<.016])/np.polyval(z,c-mid) for c in q if z is not None and (abs(u-c)<.016).sum()>=max(1,.016/exp)]
            frac=len(L)/len(q)
            if mode=='raw':assert abs(frac-float(r['box_fraction']))<1.e-10
            out.append(dict(mode=mode,sector=s,k=r['k'],t=mid,n=sum(m),fraction=frac,worst=max(L)if L else '',
                         included=int((frac>=.94) and r['overlap']=='0'),overlap=r['overlap']))
    store('nondetection.csv',out)
def control_set():
    """Control windows remain fixed. Also test the refitted orbit's signal centre and shape."""
    cmp=readtab(O/'time_controls.csv')
    assert len(cmp)==1151
    v=np.array(getj(D/'fit_all.json')['v'])
    g=geometry(v)
    def revised(j):
        n=g[j]['tmin'];x=np.arange(-.52,.521,.001)
        f=pr.assigned(v,pr.state(v[:16],n+x))[0]
        return n,interp1d(x,f/f.max(),bounds_error=False,fill_value=0.)
    old=[(x[1],px.template(x[1])[0]) for x in px.EVENTS[1:3]]
    new=[revised(j) for j in [1,2]]
    curves={}
    for s in (94,101,102,103):
        z=fits.getdata(S/f's{s}.fits',1);m=(z.QUALITY==0)&np.isfinite(z.SAP_FLUX)
        curves[s]=z.TIME[m].astype(float),frame(s)['add'][m]/86400,z.SAP_FLUX[m]
    for key,(sh,deep) in [('raw',old),('all',old),('refit',new)]:
        c,template=sh
        windows=[dict(sector=101,mid=c)]+cmp
        result=[]
        for j,r in enumerate(windows):
            s=int(r['sector']);mid=float(r['mid'])
            t,dt,y=curves[s];u=t-mid if key=='raw' else (t+dt)-mid
            m=abs(u)<.294
            val,_,mad,_=px.fit_event(u[m],y[m],template,.104,2,False)
            if key=='raw' and j and abs(val-float(r['depth']))>1.e-9:raise ValueError('Temporal control mismatch')
            result.append(dict(role='control' if j else 'signal',sector=s,mid=mid,n=sum(m),depth=val,mad=mad))
        store('temporal_'+key+'.csv',result)
        yield key,sh,deep,result
def spatial():
    # Keep the published 293 control centres fixed. Only change pixel time coordinates.
    raw=readtab(O/'spatial_controls.csv')
    assert len(raw)==294 and raw[0]['role']=='signal'
    fn,t,img,X,Y=px.cut(101);d=frame(101);i=np.searchsorted(d['cut'],t)
    corr=d['cut_target'][i];y,x=np.indices(img.shape[1:])
    A=np.c_[np.ones(x.size),x.ravel(),y.ravel()]
    def clean(z):return z-A@np.linalg.lstsq(A,z,rcond=None)[0]
    def diff(tm,mid,tpl,w):
        m=abs(tm-mid)<w;a=tm[m]-mid
        return clean(np.linalg.lstsq(np.c_[np.ones(len(a)),a,a*a,-tpl(a)],img[m].reshape(sum(m),-1),rcond=None)[0][-1])
    summary=[]
    for mode,(m1,shallow),(m2,deep),phot in control_set():
        tm=t if mode=='raw' else corr
        ref=diff(tm,m2,deep,.365)
        out=[]
        subset=[r for r in phot if r['sector']==101]
        for j,r in enumerate(subset):
            mid=r['mid']
            if j and mid!=float(raw[j]['btjd']):raise ValueError('Spatial control mismatch')
            u=diff(tm,mid,shallow,.324)
            k=u@ref/(ref@ref)
            out.append(dict(role=r['role'],mid=mid,sap_depth=r['depth'],scale=k,correlation=u@ref/np.linalg.norm(u)/np.linalg.norm(ref),depth=k*.1458855947))
        if mode=='raw':
            for k,k0 in [('correlation','correlation'),('sap_depth','sap'),('depth','depth')]:
                np.testing.assert_allclose(pr.col(out,k),pr.col(raw,k0),rtol=0,atol=1.e-9)
        store('spatial_'+mode+'.csv',out)
        largest=max(out[1:],key=lambda x:x['sap_depth'])
        summary.append(dict(mode=mode,centre=m1,deep=m2,interval_hr=24*(m2-m1),sap=phot[0]['depth'],n_sap=len(phot)-1,
             deeper=sum(z['depth']>phot[0]['depth'] for z in phot[1:]),max_sap=max(z['depth'] for z in phot[1:]),
             projection=out[0]['depth'],corr=out[0]['correlation'],n_spatial=len(out)-1,max_spatial=max(z['depth'] for z in out[1:]),
             sector101_max_sap_mid=largest['mid'],ctl_projection=largest['depth'],ctl_corr=largest['correlation']))
    store('control_summary.csv',summary)
if __name__=='__main__':templates();coverage();spatial()

