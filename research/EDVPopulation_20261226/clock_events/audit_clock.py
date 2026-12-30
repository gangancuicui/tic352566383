"""TIC 352566383: exact FFI joins, cached TESS / SSB light times and Earth-centred control."""
from pathlib import Path
import io,sys,os,csv,json,hashlib,zipfile
from functools import lru_cache
BASE=Path(__file__).resolve().parent
R=BASE.parents[1];S=R/'survey';O=R/'results'
P=R.parents[1]/'EDVPopulation/data/meta/tess_icrf.json'
basis=os.environ.get('CLOCK352','tess')
if basis not in ('tess','earth'):raise ValueError('Set CLOCK352 to tess or earth')
D=BASE if basis=='tess' else BASE/'earth'
D.mkdir(exist_ok=True)
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
os.environ['MPLCONFIGDIR']=str(BASE/'.plotcache')
sys.path.insert(0,str(R.parent/'build/deps'))
import numpy as np
from astropy.io import fits
from astropy.coordinates import get_body_barycentric,SkyCoord
from astropy.constants import au,c
from astropy.time import Time
from astropy.utils import iers
from scipy.interpolate import CubicSpline
iers.conf.auto_download=False
SEC=[13,27,67,94,101,102,103]
RA,DEC=326.37442412627,-76.60948994548
def readtab(f):
    with Path(f).open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def store(fn,rr):
    f=D/fn
    if f.parent.resolve()!=D:raise ValueError(str(f))
    rr=list(rr)
    if not rr:raise ValueError(fn)
    with f.open('w',newline='',encoding='utf8') as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in rr for k in r)))
        w.writeheader();w.writerows(rr)
def savej(fn,data):
    f=D/fn
    if f.parent.resolve()!=D:raise ValueError(str(f))
    f.write_text(json.dumps(data,indent=2,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf8')
def getj(f):return json.loads(Path(f).read_bytes())
def digest(f):
    with Path(f).open('rb')as h:return hashlib.file_digest(h,'sha256').hexdigest()
@lru_cache(None)
def ephemeris():
    j=getj(P);body=j.get('result','')
    for marker in ['TESS (spacecraft) (-95)','Solar System Barycenter (0)','KM-S','GEOMETRIC cartesian states','ICRF','JDTDB','$$SOE','$$EOE']:
        if marker not in body or 'error' in j:raise ValueError('Invalid JPL vector header '+marker)
    a=np.loadtxt(io.StringIO(body.split('$$SOE')[1].split('$$EOE')[0]),delimiter=',',usecols=(0,2,3,4))
    if a.shape!=(24241,4) or not np.isfinite(a).all() or not np.array_equal(a[:,0],2458320.+np.arange(24241)/8):raise ValueError('Wrong JPL interval or step')
    bt=a[:,0]-2457000;vec=a[:,1:]/c.to_value('km/s')
    coarse=CubicSpline(bt[::2],vec[::2],extrapolate=False)
    err=np.linalg.norm(coarse(bt[1::2])-vec[1::2],axis=1)
    if err.max()>.05:raise ValueError('Check JPL sampling')
    meta=dict(basis=basis,sha256=digest(P),response_sha256=j['raw_sha256'],url=j['url'],rows=len(a),start_jd=a[0,0],stop_jd=a[-1,0],
              coarse_n=len(err),coarse_median_s=np.median(err),coarse_p99_s=np.percentile(err,99),coarse_max_s=max(err),ra_deg=RA,dec_deg=DEC)
    return CubicSpline(bt,vec,extrapolate=False),meta
def path(s):return S/(('pix' if s in [13,27] else 'small' if s in [67,103] else 'compact')+str(s)+'.zip')
def clock(s):
    with zipfile.ZipFile(path(s)) as z, fits.open(S/f's{s}.fits',memmap=False)as q:
        g,=[k for k in z.namelist() if k.endswith('.fits')]
        with fits.open(io.BytesIO(z.read(g)),memmap=False)as h:
            assert q[0].header['TICID']==352566383
            for k in ['SECTOR','CAMERA','CCD']:assert h[0].header[k]==q[0].header[k]
            assert h[0].header['SECTOR']==s
            for hd in [q,h]:
                assert hd[1].header['TIMESYS']=='TDB' and hd[1].header['BJDREFI']==2457000
            tn=SkyCoord(RA,DEC,unit='deg')
            assert tn.separation(SkyCoord(q[0].header['RA_OBJ'],q[0].header['DEC_OBJ'],unit='deg')).arcsec<2
            assert tn.separation(SkyCoord(h[0].header['RA_OBJ'],h[0].header['DEC_OBJ'],unit='deg')).arcsec<2
            a=q[1].data;b=h[1].data;cad=q[1].header['TIMEDEL']*86400
            src=a.TIME.astype(float); cn=a.CADENCENO.astype(np.int64)
            t=b.TIME.astype(float)-b.TIMECORR.astype(float)
            inc=np.diff(t)*86400/cad
            if not np.isfinite(t).all() or np.max(abs(inc-np.rint(inc)))>.02 or np.min(inc)<.95:raise ValueError('bad FFI sequence')
            ffi=int(h[1].header['FFIINDEX'])+np.r_[0,np.rint(inc).astype(int).cumsum()]
            assert int(h[0].header['FFIINDEX'])==ffi[0]==cn[0]
            ix=np.searchsorted(ffi,cn);assert np.array_equal(ffi[ix],cn) and np.all(np.diff(ix)>0)
            assert np.array_equal(cn-cn[0],np.rint((t[ix]-t[0])*86400/cad).astype(int))
            # Check filename timestamps in addition to the floating TIME values.
            names=np.asarray(b.FFI_FILE,dtype='U80')
            assert all(f'-s{s:04d}-{q[0].header["CAMERA"]}-{q[0].header["CCD"]}-' in n for n in names)
            stamps=np.array([int(v[8:11])*86400+int(v[11:13])*3600+int(v[13:15])*60+int(v[15:17]) for v in names])
            name_err=np.max(abs(stamps-stamps[0]-(ffi-ffi[0])*cad))
            if name_err>4:raise ValueError((s,'date mismatch',name_err))
            grid=np.linspace(min(t),max(t),180)
            def earth(tm):
                p=get_body_barycentric('earth',Time(tm+2457000,format='jd',scale='tdb')).xyz.to_value('au').T
                return (p@tn.cartesian.xyz.value)*(au/c).to_value('s')
            geo=CubicSpline(grid,earth(grid))(t)
            interpol_err=max(abs(geo[::130]-earth(t[::130])))
            if interpol_err>1.e-4:raise ValueError('Earth interpolation')
            spacecraft=ephemeris()[0](t)@tn.cartesian.xyz.value
            proj=spacecraft if basis=='tess' else geo
            target=t+proj/86400
            dt=(t[ix]-src)*86400+proj[ix]
            mask=(a.QUALITY==0)&np.isfinite(src)
            if not np.all(np.isfinite(dt)):raise ValueError('bad clock')
            missed=np.setdiff1d(np.arange(len(ffi)),ix)
            extras=[dict(sector=s,cut_row=int(j),ffi_index=ffi[j],name=names[j],raw_tdb=t[j],btjd_target=target[j],cut_flag=b.QUALITY[j])for j in missed]
            out=dict(sector=s,basis=basis,cam=h[0].header['CAMERA'],ccd=h[0].header['CCD'],cut=path(s).name,cadence_s=round(cad),qlp_n=len(cn),cut_n=len(ffi),matched=len(ix),ffi_only=len(missed),good=sum(mask),first_ffi=ffi[0],last_ffi=ffi[-1],max_filename_err_s=name_err,max_earth_interp_err_s=interpol_err)
            for key,v in [('add',dt),('qlp_minus_raw',(src-t[ix])*86400),('cut_minus_target',(b.TIME-target)[ix]*86400),('tess_minus_earth',(spacecraft-geo)[ix])]:
                for j,val in zip(['p01','median','p99'],np.percentile(v[mask],[1,50,99])):out[key+'_'+j+'_s']=val
            frame=dict(cad=cn,idx=ix,qlp=src,flag=a.QUALITY.astype(np.int64),add=dt,cut=cnum(b.TIME),cut_target=target,tess_minus_earth=spacecraft-geo,ffi=ffi,cutflag=b.QUALITY.astype(np.int64),raw=t)
            return out,extras,frame
def cnum(a):return np.asarray(a,dtype=float)
@lru_cache(None)
def frame(s):
    with np.load(D/'frames.npz')as z:return {k.split('_',1)[1]:z[k] for k in z if k.startswith(f's{int(s)}_')}
def shift(s,t):
    d=frame(s)
    if np.min(t)<d['qlp'][0] or np.max(t)>d['qlp'][-1]:raise ValueError('outside QLP span')
    return np.interp(t,d['qlp'],d['add'])
def build():
    meta=[];lost=[];buf={}
    savej('ephemeris.json',ephemeris()[1])
    for s in SEC:
        row,no,pack=clock(s);meta.append(row);lost.extend(no)
        buf.update({f's{s}_{k}':v for k,v in pack.items()})
        print(s,row['qlp_n'],row['ffi_only'],round(row['add_median_s'],4),flush=True)
    store('sectors.csv',meta);store('only_cut.csv',lost)
    np.savez_compressed(D/'frames.npz',**buf)
if __name__=='__main__':build()

