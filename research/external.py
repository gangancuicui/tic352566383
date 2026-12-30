"""External photometry at *all* available times. Never refit the reference orbit here."""
from predict import *
from collections import Counter
from scipy.optimize import least_squares
def asdata(sub):
 name='asas_subtracted_ref.csv' if sub else 'asdefault.csv'
 with (SUR/name).open(encoding='utf8') as f:rs=list(csv.DictReader(line for line in f if not line.startswith('#')))
 data=[]
 if len(set(r['image'] for r in rs))!=len(rs):raise ValueError('duplicate image')
 for r in rs:
  k='flux_mjy' if sub else 'flux'
  if not r[k]:continue
  t=float(r['bjd'])-2457000
  if sub:
   if r['source_id']!='153094824' or r['product']!='sub_ref':raise ValueError(r)
   ok=r['native_quality']=='0' and r['good_image']=='1' and float(r['flux_mjy'])>0 and 0<float(r['flux_err_mjy'])<.05*float(r['flux_mjy'])
  else:ok=r['quality']=='0' and r['detected']=='1' and 0<float(r['mag_err'])<.05
  if not ok:continue
  data.append((t,float(r[k]),float(r['flux_err_mjy' if sub else 'flux_err']),r['camera']+'_'+r['field']+'_'+r['band'],r['band'],r['image']))
 return sorted(data)
def wise(prod):
 f,suf=(prod+'.csv','_ep' if prod=='allwise' else '')
 a=rows(SUR/f)
 if not a:return []
 tt=bjd(col(a,'mjd'));data=[]
 for band in ('w1','w2'):
  for i,r in enumerate(a):
   j=int(band[1])-1
   if not r[band+'mpro'+suf] or not r[band+'sigmpro'+suf]:continue
   if r['cc_flags'][j]!='0' or float(r['qi_fact'])<.8 or r['moon_masked'][j]!='0' or int(r['nb'])!=1 or float(r.get('qual_frame',10))<5:continue
   mag=float(r[band+'mpro'+suf]);se=float(r[band+'sigmpro'+suf])
   if not (0<se<.065):continue
   flux=10**(-.4*(mag-11))
   data.append((tt[i],flux,flux*.921034*se,band,band,str(i)))
 return sorted(data)
def gaiaflux():
 a=gaia('PHOTOMETRY');data=[]
 for k in ['g','bp','rp']:
  for r in a:
   if r[k+'_flux'] and r[k+'_flux_error'] and float(r[k+'_flux'])>0 and float(r[k+'_flux_over_error'])>30:
    data.append((btcb(float(r[k+'_obs_time'])),float(r[k+'_flux']),float(r[k+'_flux_error']),k.upper(),k.upper(),r['transit_id']))
 return sorted(data)
def groups(name,data):
 t,y,e,c,b,ids=map(np.array,zip(*data));isAS=name.startswith('AS')
 controls=np.ones(len(t),bool);ref=np.zeros(len(t)); nref=np.zeros(len(t),int)
 for g in np.unique(c):
  ind=np.where(c==g)[0]
  if len(ind)<16:
   controls[ind]=False;continue
  for i in ind:
   u=ind[abs(t[ind]-t[i])>(.5 if isAS else .23)]
   u=u[np.argsort(abs(t[u]-t[i]))[:100 if isAS else 30]]
   if len(u)<10:controls[i]=False;continue
   ref[i]=np.median(y[u]);nref[i]=len(u)
 fl=1-y[controls]/ref[controls];err=e[controls]/ref[controls]
 t,c,b,ids,nref=[z[controls] for z in [t,c,b,ids,nref]]
 if not np.all(np.isfinite(t+fl+err)) or len(t)==0:raise ValueError(name)
 # Visit bins never pool two bands, detectors, cameras, pointings or Gaia transit IDs.
 rows0=[];ind0=[]
 for g in np.unique(c):
  idx=np.where(c==g)[0]
  for m in np.split(idx,np.where(np.diff(t[idx])>.03)[0]+1):
   if np.ptp(t[m])>.045:raise ValueError('too wide')
   j=m[0];r=dict(source=name,band=b[j],camera=g,images='|'.join(ids[m]),btjd=t[m].mean(),n=len(m),controls=min(nref[m]),loss=np.mean(fl[m]),se=np.sqrt(np.sum(err[m]**2))/len(m))
   rows0.append(r);ind0.append(m)
 print(name,'filtered',len(data),'calibrated',len(t),'visits',len(rows0),flush=True)
 return rows0
def reference(t):
 v=solution();x=v[:16];r=state(x,t);amp,kind=assigned(v,r);p=apparent(r)/RS/x[-1]
 dist=np.stack([np.linalg.norm(p[:,a,:2]-p[:,b,:2],axis=1) for a,b in [(0,1),(0,2),(1,2)]])
 return amp,kind,dist
def loadvisits():
 data=[]
 # All 21 post-cryogenic exposures for this target also occur in AllWISE.
 # Select one reduction per frame before measuring baselines or scoring visits.
 allwise={r['frame_id'] for r in rows(SUR/'allwise.csv')}
 post={r['scan_id']+r['frame_num'].zfill(3) for r in rows(SUR/'allsky_2band_p1bs_psd.csv')}
 if len(post)!=21 or not post.issubset(allwise):raise ValueError('Check WISE frame overlap for this archive snapshot')
 for name,d in [('AS',asdata(False)),('ASdiff',asdata(True)),('Gaia',gaiaflux()),('neowise',wise('neowise')),('allwise',wise('allwise'))]:
  if d:data.extend(groups(name,d))
 data.sort(key=lambda r:r['btjd']);t=col(data,'btjd')
 amp,kind,ds=reference(t)
 h=rows(OUT/'inner_history.csv');cent=col(h,'btjd');kk=col(h,'k',int);bb=col(h,'b');vv=col(h,'speed');parity=col(h,'secondary',int)
 ids=np.searchsorted((cent[1:]+cent[:-1])/2,t)
 years=utc(t).ymdhms.year
 for i,r in enumerate(data):
  j=ids[i];r.update(year=int(years[i]),pred=amp[i],kind=kind[i],dAB=ds[0,i],dAC=ds[1,i],dBC=ds[2,i],k=kk[j],sec=parity[j],dt_h=(t[i]-cent[j])*24,b=bb[j],speed=vv[j])
 write('visits.csv',data)
 return data
def assess(data):
 y=col(data,'loss');t=col(data,'btjd');pred=col(data,'pred');kind=col(data,'kind',str);source=col(data,'source',str)
 m=(col(data,'dAC')<2.)|(col(data,'dBC')<1.1)
 for i in np.where(m)[0]:
  a=data[i];print('outer',a['images'],a['band'],a['source'], np.round([t[i],y[i],pred[i],a['se']],5),kind[i])
 write('outer_check.csv',[data[i] for i in np.where(m)[0]])
 # Candidate-blind control distribution. Include every outlier, even those with no model eclipse.
 n=(source=='AS')&(pred==0)
 print('outliers',[(round(t[i],4),round(y[i],3))for i in np.where(n&(y>.05))[0]])
 print('external peaks',Counter(kind[pred>.025]))
 write('outliers.csv',[r for r in data if r['loss']>.04 or r['pred']>.02])
 scores=[]
 for src in np.unique(source):
  for mask,label in [(pred==0,'outside'),(kind=='BonA','inner'),(kind=='AonB','secondary'),(kind=='ConA','tertiary'),(kind=='AonC','occultation'),(np.ones(len(t),bool),'all')]:
   ix=(source==src)&mask
   if not ix.any():continue
   scores.append(dict(source=src,group=label,n=ix.sum(),dates=len(np.unique(np.round(t[ix],1))),observed=y[ix].mean(),expected=pred[ix].mean(),rms=rms(y[ix]-pred[ix]),constant=rms(y[ix]),mad=mad(y[ix])))
 write('external_scores.csv',scores)
def parity(data):
 # Empirical alternatives have the same conjunction clock and speeds as the frozen orbit.
 v=solution();T=read('reference.json')['pole_period'];scores=[];output=[];grid=[]
 for label,src,band in [('all',['AS','neowise','allwise','Gaia'],['G','g','V','w1']),('optical',['AS','Gaia'],['g','V','G']),('diff',['ASdiff'],['V','g']),('WISE',['neowise','allwise'],['w1']),('AS',['AS'],['g','V'])]:
  for j in [0,1]:
   a=[r for r in data if r['source'] in src and r['band'] in band and r['sec']==j and abs(r['dt_h'])<3.60 and r['dAC']>2 and r['dBC']>1.1]
   if len(a)<5:continue
   t=col(a,'btjd');yr=col(a,'year',int);k=col(a,'k',int);y=col(a,'loss');geom=col(a,'pred')
   dt=col(a,'dt_h')/24;speed=col(a,'speed');b=col(a,'b')
   w=np.array([1/np.sqrt(sum(k==i)) for i in k]);q=np.sum(w*w)
   if j:rb,scale,mult=1/v[16],v[16],v[18]
   else:rb,scale,mult=v[16],1.,1.-v[18]-v[19]
   from light import dip
   def loss_bb(B):return dip(dt/scale,np.asarray(B)/scale,speed,rb,mult,*((.48,.16) if j else (.37,.19)))
   def err(yhat):return np.linalg.norm(w*(y-yhat))/np.sqrt(q)
   def constant(m):
    zz=np.linspace(0.,1.35,301)
    p=loss_bb(zz[:,None])
    return p[np.argmin(np.sum((((p-y)*w)[:,m])**2,axis=1))]
   def seasonal(per,m):
    ph=(t-1657.)*2*np.pi/(365.25*per)
    A=np.c_[np.ones(len(t)),np.cos(ph),np.sin(ph)]
    # Limited local starts. For comparisons these use no fitted dynamical b values.
    seeds=[np.array([.45,1.8*np.cos(angle),1.8*np.sin(angle)]) for angle in np.arange(0,2*np.pi,np.pi/3)]
    seeds+=[np.array([.72,.14,.1]),np.array([.8,-.4,-.2])]
    def fun(p):return ((loss_bb(A@p)-y)*w)[m]
    fits=[least_squares(fun,q0,bounds=(-3.2,3.2),max_nfev=90,ftol=1e-7)for q0 in seeds]
    return loss_bb(A@min(fits,key=lambda r:r.cost).x)
   z={'frozen':geom,'zero':np.zeros(len(y)),'constant':np.zeros(len(y))}
   if j==0 and label in ('all','optical','AS','diff'):z.update({key:np.zeros(len(y))for key in ['sameP','halfP','doubleP']})
   for y0 in np.unique(yr):
    m=yr!=y0
    z['constant'][~m]=constant(m)[~m]
    if 'sameP' in z:
     for key,f in [('sameP',1.),('halfP',.5),('doubleP',2.)]:z[key][~m]=seasonal(T*f,m)[~m]
   for key,yh in z.items():
    scores.append(dict(data=label,secondary=j,model=key,visits=len(y),events=len(set(k)),years=len(set(yr)),rms=err(yh)))
   if label=='all':
    output.extend(dict(source=r['source'],year=r['year'],k=r['k'],secondary=j,btjd=r['btjd'],dt_h=r['dt_h'],loss=r['loss'],weight=w[i]**2,**{q:z[q][i] if q in z else '' for q in ['frozen','constant','zero','sameP','halfP','doubleP']})for i,r in enumerate(a))
    if j==0:
     for pp in np.arange(3.,20.051,.10):grid.append(dict(period=pp,rms=err(seasonal(pp,yr>0))))
   print(label,j,len(y),len(set(k)),{key:round(err(value),5) for key,value in z.items()},flush=True)
 write('year_holdout.csv',output);write('same_type.csv',scores);write('period_scan.csv',grid)
if __name__=='__main__':
 a=loadvisits();assess(a);parity(a)

