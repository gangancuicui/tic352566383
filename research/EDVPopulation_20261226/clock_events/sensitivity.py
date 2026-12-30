"""Branch-local sensitivity, original holdout definition, and external same-epoch checks."""
from original import *
def masses(v):
    pin,pout=pr.mean_periods(v[:16])
    return {**pr.params(v),'mean_pin':pin,'mean_pout':pout,'pole_period':pr.pole(v)[0]}
def metrics():
    pars=[];comparison=[];reports=[];times=[];observed=[]
    pub=getj(O/'reference.json')
    error={r['quantity']:float(r['sd']) for r in readtab(O/'intervals.csv')}
    error['pole_period']=error['period']
    v1=np.array(getj(D/'fit_all.json')['v'])
    for mode in ['native','all','late','aligned']:
        v=v0 if mode=='native' else np.array(getj(D/f'fit_{mode}.json')['v'])
        data=masses(v)
        if mode=='native':
            for k,u in data.items():
                if abs(u-pub[k])>1.e-7:raise ValueError((k,u,pub[k]))
        for k,u in data.items():
            sigma=error.get(k)
            pars.append(dict(mode=mode,field=k,old=pub[k],value=u,delta=u-pub[k],local_sd=sigma,delta_in_sd=(u-pub[k])/sigma if sigma else None))
        shifted(mode)
        for tag,u in [('fixed',v0),('refitted',v)]:
            if tag=='refitted' and mode=='native':continue
            comparison.append(dict(clock=mode,fit=tag,**score(u)))
        # Re-evaluate the original 11+11 timing summaries on their revised clock.
        a,b,*_=pf.inputs()
        for tag,rr in [('primary',a),('secondary',b)]:
            tt=pf.col(rr,'tc')
            if mode in ['all','aligned']:tt+=np.array([shift(int(q['sector']),float(q['tc'])) for q in rr])/86400
            j=pf.col(rr,'k');r=pr.state(v[:16],tt)
            dt,bi,speed,_=pr.impact(r,v[:16])
            delay=-(r[:,0,2]+v[14]*r[:,1,2])/(1+v[14])/pr.C
            cf=np.polyfit(j,tt,1);oc=tt-np.polyval(cf,j)
            etv=oc-delay+np.polyval(np.polyfit(j,delay,1),j)
            reports.append(dict(clock=mode,tag=tag,period=cf[0],t0=cf[1],span_min=np.ptp(oc)*1440,rms_min=pf.rms(oc)*1440,ltte_rms_min=pf.rms(etv)*1440,
                         model_rms_min=pf.rms(dt)*1440))
            for k,z in enumerate(rr):
                times.append(dict(clock=mode,tag=tag,sector=z['sector'],cycle=z['k'],measured=tt[k],predicted=tt[k]+dt[k],oc_min=oc[k]*1440,model_resid_min=-dt[k]*1440))
    store('models.csv',comparison);store('parameters.csv',pars);store('timing.csv',reports);store('inner_clocks.csv',times)
    old=getj(O/'photo_main.json');ret=getj(D/'fit_all.json')
    store('elements.csv',(dict(field=k,native=a,all=b,delta=b-a,sd=sd,delta_in_sd=(b-a)/sd) for k,a,b,sd in zip(pf.ALL,v0,v1,np.sqrt(np.diag(old['cov'])))))
    # An actual integration at all five exposure nodes catches any time-origin error in the quadratic approximation.
    for label,v in [('native',v0),('all',v1),('aligned',np.array(getj(D/'fit_aligned.json')['v']))]:
        shifted(label)
        j,s,t,dt,ew,y,se=pf.phot()
        anchor=np.concatenate(pf.frames()[:3])[j]
        u=(anchor+dt)[:,None]+ew[:,None]*pf.X/2
        loss,_=pr.assigned(v,pr.state(v[:16],u.ravel()))
        z=pf.evalfit(v,detail=True)
        exact=(loss.reshape(u.shape)@(pf.WQ/2))*np.array(z['sc'])[np.searchsorted(np.unique(s),s)]
        d=(z['pred']-exact)*1.e3
        for name,m in [('all',j>=0),('primary',j<11),('secondary',(j>=11)&(j<22)),('S101',j==22),('S102',j==23)]:
            observed.append(dict(clock=label,group=name,n=sum(m),rms_ppt=pf.rms(d[m]),max_ppt=max(abs(d[m]))))
    store('direct_check.csv',observed)
def catalog():
    # Keep the catalog's published times unchanged in one test. Only in a separate
    # sensitivity test do we hypothesise that they use the identical QLP product.
    rows=readtab(O/'catalog_events.csv');ret=[]
    for mode in ['native','fixed_catalog','if_same_qlp']:
        v=v0 if mode=='native' else np.array(getj(D/'fit_all.json')['v'])
        u=pr.col(rows,'btjd')
        if mode=='if_same_qlp':
            u+=np.array([shift(int(r['sector']),float(r['btjd'])) for r in rows])/86400
        pred,kind=pr.assigned(v,pr.state(v[:16],u))
        inner=[r for r in readtab(D/'inner_clocks.csv') if r['clock']==('native' if mode=='native' else 'all') and r['tag']=='primary']
        for j,r in enumerate(rows):
            close=min(inner,key=lambda q:abs(float(q['measured'])-u[j]))
            delta=(float(close['measured'])-u[j])*1440
            if mode=='native':
                if kind[j]!=r['identification'] or abs(pred[j]*1000-float(r['model_ppt']))>1.e-5:raise ValueError('Catalog replay')
            ret.append(dict(mode=mode,line=r['line'],sector=r['sector'],original=r['btjd'],tested=u[j],classification=kind[j],loss_ppt=pred[j]*1000,
                         cycle=close['cycle'] if abs(delta)<60 else '',difference_min=delta if abs(delta)<60 else ''))
    store('catalog_check.csv',ret)
def holdouts():
    vals=[]
    for s in [101,102]:
        base=float(next(r for r in readtab(O/'tess_events.csv') if int(r['sector'])==s)['tc'])
        now=float(next(r for r in readtab(D/'empirical.csv') if r['event'].endswith(str(s)))['tc_new'])
        for name,v,tc in [('published',np.array(getj(O/f'photo_omit{s}.json')['v']),base),
                          ('old_model_new_centre',np.array(getj(O/f'photo_omit{s}.json')['v']),now),
                          ('new_model_new_centre',np.array(getj(D/f'fit_all_omit{s}.json')['v']),now)]:
            state=pr.state(v[:16],np.array([tc]))
            dt,b,sp,_=pr.impact(state,v[:16],2)
            vals.append(dict(omitted=s,comparison=name,btjd=tc,tangent_model_minus_data_min=dt[0]*1440,b=b[0],loss_at_tc=pr.assigned(v,state)[0][0],mutual=pr.mutual(v[:16])))
    store('holdout.csv',vals)
def external():
    visits=readtab(O/'visits.csv')
    m=[z for z in visits if z['source'] in ('AS','neowise','allwise','Gaia') and z['band'] in ('G','g','V','w1') and z['sec']=='0' and abs(float(z['dt_h']))<3.6 and float(z['dAC'])>2.0 and float(z['dBC'])>1.1]
    assert len(m)==134 and len(set(z['k'] for z in m))==82
    clk=[];direct=[]
    a=[z for z in visits if z['source']=='AS' and z['kind']=='ConA'];assert len(a)==5
    for group,z in [('primary',m),('ConA',a)]:
        y=pr.col(z,'loss');t=pr.col(z,'btjd');k=pr.col(z,'k')
        wt=np.array([1./np.sum(k==x) for x in k]) if group=='primary' else np.ones(len(t))
        for mode in ['native','all']:
            v=v0 if mode=='native' else np.array(getj(D/'fit_all.json')['v'])
            pred,kind=pr.assigned(v,pr.state(v[:16],t))
            if mode=='native':np.testing.assert_allclose(pred,pr.col(z,'pred'),atol=1.e-6)
            clk.append(dict(category=group,clock=mode,n=len(t),rms_ppt=np.sqrt(np.average((pred-y)**2,weights=wt))*1000,zero_ppt=np.sqrt(np.average(y**2,weights=wt))*1000,
                  positive=sum(pred>0),max_delta_ppt=np.max(abs(pred-pr.col(z,'pred')))*1000))
            for j,x in enumerate(z):direct.append(dict(category=group,clock=mode,time=t[j],source=x['source'],band=x['band'],loss=y[j],pred=pred[j],kind=kind[j]))
    store('external.csv',clk);store('external_visits.csv',direct)
if __name__=='__main__':metrics();catalog();holdouts();external()

