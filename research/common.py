"""Shared I/O and numerical conventions for the TIC 352566383 reanalysis."""
import csv, io, json, numpy as np
from pathlib import Path
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy.utils import iers
from scipy.interpolate import CubicSpline
from functools import lru_cache

iers.conf.auto_download=False
ROOT=Path(__file__).resolve().parent
RAW=ROOT/'survey'
SUR=ROOT/'survey'
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
ID='6356509335602834944'
RA,DEC=326.37442412627,-76.60948994548
G=0.0002959122082855911
RS=0.00465046726096
C=173.14463267424
T0=1657.17
H=6.970
SECTORS=(13,27,67,94,101,102,103)

def rows(path):
    with open(path,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def gaia(kind):
    a=rows(RAW/('EPOCH_'+kind+'.dat'))
    if not a or {r['source_id'] for r in a}!={ID}: raise ValueError(kind)
    return a

def col(a,key,dtype=float):
    return np.array([r[key] for r in a],dtype=dtype)

def write(name,records):
    records=list(records)
    if not records: raise ValueError('No rows: '+name)
    with (OUT/name).open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(records)

def save(name,data):
    (OUT/name).write_text(json.dumps(data,indent=2,allow_nan=False,default=lambda x:x.tolist())+'\n',encoding='utf8')

def read(name):
    return json.loads((OUT/name).read_text(encoding='utf8'))

def rms(a):
    return np.sqrt(np.mean(np.square(a)))

def mad(a):
    return 1.4826*np.median(abs(a-np.median(a)))

def btcb(t):
    return Time(2455197.5+np.asarray(t),format='jd',scale='tcb').tdb.jd-2457000

def correction(t):
    r,d=np.deg2rad([RA,DEC])
    return get_body_barycentric('earth',t).xyz.to_value('au').T@np.array([np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)])/C

def bjd(mjd):
    t=Time(mjd,format='mjd',scale='utc')
    return t.tdb.jd-2457000+correction(t)

def utc(t):
    t=np.asarray(t)
    obs=Time(2457000+t,format='jd',scale='tdb')
    for _ in range(3):
        obs=Time(2457000+t-correction(obs),format='jd',scale='tdb')
    return obs.utc

