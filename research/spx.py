"""SPHEREx checks. Use target wavelengths, local sky and visit-excluded continuum."""
from predict import *

from spx_fetch import DIR,identifier
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares
from astropy.wcs import WCS,FITSFixedWarning
from astropy.io import fits
import warnings,hashlib
warnings.filterwarnings('ignore',category=FITSFixedWarning)
def extract():
    index=rows(RAW/'spx.csv')
    wave={}
    data=[]
    for r in index:
        key=identifier(r)
        f=DIR/(key+'.fits')
        meta=json.loads(f.with_suffix('.json').read_text(encoding='utf8'))
        if hashlib.sha256(f.read_bytes()).hexdigest()!=meta['sha256']:raise ValueError(key)
        with fits.open(f) as h:
            a=h[1].header;band=key[-2:];kind=r['obs_collection'],band
            if len(h)!=meta['hdus'] or a['OBSID']!=key[:-2] or int(a['DETECTOR'])!=int(key[-1]):raise ValueError(f)
            if len(h)==7:
                z=h['WCS-WAVE'].data[0]
                wave[kind]=RegularGridInterpolator((z[1],z[0]),z[2][:,:,0],bounds_error=False,fill_value=None)
            img=h[1].data-h[4].data
            flags=h[2].data.astype('int64')
            bad=((flags&~((1<<21)|(1<<12)|(1<<28)))!=0)|~np.isfinite(img)
            wcs=WCS(a)
            (x,xn),(y,yn)=wcs.all_world2pix([RA,326.3708934269],[DEC,-76.6257964963],0)
            pos=[y+2-a['CRPIX2W'],x+2-a['CRPIX1W']]
            um=wave[kind](pos).item()
            Y,X=np.indices(img.shape)
            d=np.hypot(X-x,Y-y)
            sky=(d>4)&(d<10)&~bad&(np.hypot(X-xn,Y-yn)>3.5)
            sky_ok=sky.sum()>=20
            net=np.where(bad,0.,img-np.median(img[sky])) if sky_ok else None
            xy=wcs.pixel_to_world(x,y)
            edges=[xy.spherical_offsets_to(wcs.pixel_to_world(x+u,y+v)) for u,v in [(1,0),(0,1)]]
            area=abs(np.linalg.det([[b.rad for b in e] for e in edges]))
            def aperture(radius):
                a=(np.arange(8)+.5)/8-.5
                b=np.hypot((X-x)[:,:,None,None]+a,(Y-y)[:,:,None,None]+a[:,None])
                return np.sum(net*np.mean(b<=radius,axis=(2,3)))*area*1e9
            edge=min(x,y,img.shape[1]-1-x,img.shape[0]-1-y)<3.5
            halo=bool(np.any(((flags&(1<<28))!=0)&(d<1.5)))
            badcore=np.any(bad&(d<1.5))
            bad25=int(np.sum(bad&(d<2.5)))
            temp=np.exp(-.5*(d/.91)**2)
            use=(d<3.5)&~bad
            core=np.sum(net[use]*temp[use])/np.sum(temp[use]**2)*area*1e9 if sky_ok and np.sum(temp[use]**2)>0 else np.nan
            f20,f25=(aperture(2),aperture(2.5)) if sky_ok else (np.nan,np.nan)
            valid=sky_ok and not(edge or badcore) and min(f20,f25)>0
            data.append(dict(key=key,release=kind[0],band=band,mjd=a['MJD-AVG'],um=um,x=x,y=y,flags=int(flags.flat[d.argmin()]),
                        sky_n=int(sky.sum()),edge=int(edge),halo=int(halo),bad25=bad25,loose=int(valid),strict=int(valid and not halo and not bad25),mJy20=f20,mJy25=f25,psf=core))
    if len(wave)!=12:raise ValueError('incomplete wavelength coverage')
    return data


def process(a):
 v=solution()
 t=bjd(col(a,'mjd'));p=apparent(state(v[:16],t))/(RS*v[15]);radii=np.r_[1.,v[16:18]]
 for i,k in [(0,1),(0,2),(1,2)]:
  d=np.linalg.norm(p[:,k,:2]-p[:,i,:2],axis=1)
  print('closest',i,k,min(d),radii[i]+radii[k],sum(d<radii[i]+radii[k]))
  for row,dd in zip(a,d):row['d'+'ABC'[i]+'ABC'[k]]=dd
 h=[q for q in rows(OUT/'inner_history.csv') if int(q['secondary'])==0]
 tc=col(h,'btjd');j=np.searchsorted((tc[1:]+tc[:-1])/2,t)
 dt=t-tc[j];s=col(h,'speed')[j];k=col(h,'k',int)[j]
 from light import dip
 const=dip(dt,.30,s,v[16],.92,.15,.10)
 for i,row in enumerate(a):
  row.update(btjd=t[i],k=k[i],dt_h=24*dt[i],constant=const[i],aperture='',small='',quadratic='',template='',loose_ap='')
 out=[]
 for band in sorted(set(col(a,'band',str))):
  ids=np.where(col(a,'band',str)==band)[0]
  l=np.log(col(a,'um')[ids]);l=(l-l.mean())/l.std()
  for tag,cut,key,deg in [('aperture','strict','mJy25',3),('small','strict','mJy20',3),('quadratic','strict','mJy25',2),('template','strict','psf',3),('loose_ap','loose','mJy25',3)]:
   flux=col(a,key)[ids]
   use=(col(a,cut,int)[ids]==1)&(flux>0)&np.isfinite(flux)
   A=np.vander(l,deg+1)
   for n in np.where(use)[0]:
    # Exclude the test visit and all phases near a hypothetical persistent primary.
    train=use&(abs(dt[ids])>.20)&(abs(t[ids]-t[ids[n]])>.025)
    if sum(train)<12: raise ValueError((band,tag,'too few reference points'))
    B=A[train];y=np.log(flux[train])
    fit=least_squares(lambda b:B@b-y,np.linalg.lstsq(B,y,rcond=None)[0],loss='soft_l1',f_scale=.04)
    if not fit.success:raise ValueError(fit.message)
    a[ids[n]][tag]=1.-flux[n]/np.exp(A[n]@fit.x)
   test=use&(const[ids]>.015)
   good=use&(abs(dt[ids])>.2)
   vv=np.array([float(a[i][tag]) for i in ids[good]])
   obs=np.array([float(a[i][tag]) for i in ids[test]])
   out.append(dict(band=band,method=tag,n=sum(use),controls=good.sum(),mad=mad(vv),rms=rms(vv),n_central=test.sum(),nevents=len(set(k[ids[test]])),rms_zero=rms(obs) if len(obs) else '',rms_constant=rms(obs-const[ids[test]]) if len(obs) else ''))
 write('spx_photometry.csv',a);write('spx_checks.csv',out)
 print('coverage',len(a),sum(col(a,'strict')),sum(col(a,'loose')))
 for name in ['aperture','small','quadratic','template','loose_ap']:
  filt=[r for r in a if r[name]!='' and r['constant']>.015]
  if filt:print(name,len(filt),len(set(r['k']for r in filt)),rms(col(filt,name)),rms(col(filt,name)-col(filt,'constant')))
if __name__=='__main__':process(extract())

