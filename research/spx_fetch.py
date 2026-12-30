"""Optional online source acquisition. A normal offline run never imports this."""
from common import *
import requests, re, time, threading, hashlib, concurrent.futures
from astropy.io import fits
from urllib.parse import urlencode
DIR=RAW/'cutouts'
def identifier(r):
    return r['obs_id']+r['energy_bandpassname'][-2:]

LOCAL=threading.local()
def get(args):
    r,full=args
    k=identifier(r)
    if not re.fullmatch('[a-zA-Z0-9_]+',k):raise ValueError(k)
    f=DIR/(k+'.fits')
    info=f.with_suffix('.json')
    if f.exists() and info.exists():
        if hashlib.sha256(f.read_bytes()).hexdigest()!=json.loads(info.read_text())['sha256']:raise ValueError(k)
        return
    if not hasattr(LOCAL,'http'):LOCAL.http=requests.Session();LOCAL.http.trust_env=False
    session=LOCAL.http
    for trial in range(4):
        try:
            link=r['access_url']
            if not link.startswith('https://irsa.ipac.caltech.edu/datalink/'):raise ValueError(link)
            response=session.get(link,timeout=(12,45))
            response.raise_for_status()
            path,=re.findall(r'<TD>(spherex/[^<]+/level2_[^<]+\.fits)</TD>',response.text)
            if k not in path:raise ValueError(path)
            url='https://irsa.ipac.caltech.edu/ibe/cutout?path='+path+'&ra=326.37416029&dec=-76.60942684&size=0.06'
            with session.get(url,stream=True,timeout=(12,75)) as rep:
                rep.raise_for_status()
                if full: b=rep.content
                else:
                    a=rep.raw.read(2880*36,decode_content=True)
                    end=next(i for i in range(2880,len(a),2880) if a[i:i+8]==b'XTENSION' and b'BINTABLE' in a[i:i+80])
                    b=a[:end]
            with fits.open(io.BytesIO(b)) as hd:
                if len(hd)!=(7 if full else 5) or hd[1].header['OBSID']!=k[:-2] or int(hd[1].header['DETECTOR'])!=int(k[-1]):
                    raise ValueError(k)
                if abs(hd[1].header['MJD-BEG']-float(r['t_min']))>1e-6:raise ValueError('time')
            f.write_bytes(b)
            info.write_text(json.dumps(dict(url=url,sha256=hashlib.sha256(b).hexdigest(),hdus=7 if full else 5)),encoding='utf8')
            return
        except (requests.RequestException,StopIteration,OSError,requests.packages.urllib3.exceptions.HTTPError) as error:
            if trial==3:raise
            time.sleep(2**trial)
def main():
    DIR.mkdir(exist_ok=True)
    idx=rows(RAW/'spx.csv')
    seen=set();jobs=[]
    for r in idx:
        kind=r['obs_collection'],identifier(r)[-2:]
        jobs.append((r,kind not in seen));seen.add(kind)
    if len(set(identifier(r) for r in idx))!=len(idx):raise ValueError('duplicate key')
    if not jobs:raise ValueError("empty SPHEREx listing")
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        futures={pool.submit(get,j):identifier(j[0]) for j in jobs}
        failures=[]
        for i,task in enumerate(concurrent.futures.as_completed(futures)):
            if task.exception():
                print(futures[task],repr(task.exception()),flush=True)
                failures.append(futures[task])
            if i%40==0: print(i+1,'/',len(jobs),flush=True)
        if failures:raise RuntimeError(failures)

if __name__=='__main__':main()

