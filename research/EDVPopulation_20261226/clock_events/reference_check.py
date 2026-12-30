"""Measure the two early camera/CCD reference differences without touching the parent audit."""
from audit_clock import *
def compare():
    out=[]
    for s,other in [(13,'167692429'),(27,'100226705')]:
        p=R.parents[1]/f'EDVPopulation/data/follow/{other}/pix{s}.zip'
        a=frame(s)
        with zipfile.ZipFile(p)as f:
            nm,=[n for n in f.namelist() if n.endswith('.fits')]
            with fits.open(io.BytesIO(f.read(nm)),memmap=False)as h:
                d=h[1].data;t=d.TIME.astype(float)-d.TIMECORR.astype(float)
                assert h[0].header['SECTOR']==s and h[1].header['TIMESYS']=='TDB'
                k=int(h[0].header['FFIINDEX'])+np.r_[0,np.rint(np.diff(t)/h[1].header['TIMEDEL']).astype(int).cumsum()]
                np.testing.assert_array_equal(a['ffi'],k)
                sec=(t-a['raw'])*86400
                target=fits.getheader(S/f's{s}.fits')
                out.append(dict(sector=s,target_cam=target['CAMERA'],target_ccd=target['CCD'],reference_cam=h[0].header['CAMERA'],reference_ccd=h[0].header['CCD'],
                           n=len(k),p01_s=np.percentile(sec,1),median_s=np.median(sec),p99_s=np.percentile(sec,99),ref=p.relative_to(R.parents[1]).as_posix(),sha256=digest(p)))
    store('reference_check.csv',out)
if __name__=='__main__':compare()
