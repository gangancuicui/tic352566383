"""Cross-identification, nearby stars and prior-work audit. No assumptions about binding."""
from predict import *
from astropy.coordinates import SkyCoord
def field():
 a=rows(SUR/'field.csv')
 ref=next(r for r in a if r['source_id']==ID)
 x=SkyCoord(float(ref['ra']),float(ref['dec']),unit='deg')
 other=SkyCoord(col(a,'ra'),col(a,'dec'),unit='deg')
 for r,d in zip(a,x.separation(other).arcsec):
  r.update(sep=d,g_ratio=10**(-.4*float(r['phot_g_mean_mag'])+.4*float(ref['phot_g_mean_mag'])) if r['phot_g_mean_mag'] else '')
 write('field.csv',sorted(a,key=lambda r:r['sep']))
 w=[]
 for dr in ['gaiadr3','gaiadr4']:
  q=rows(SUR/f'wide_{dr}.csv');p=next(r for r in q if r['source_id']==ID);b=next(r for r in q if r['source_id']=='6356509301243271296')
  z={}
  for k in ['parallax','pmra','pmdec']:
   z['delta_'+k]=float(b[k])-float(p[k]);z['sigma_'+k]=np.hypot(float(b[k+'_error']),float(p[k+'_error']))
  d=next(r for r in a if r['source_id']==b['source_id'])
  ds=d['sep']*1000/float(p['parallax']);dv=4.74047*np.hypot(z['delta_pmra'],z['delta_pmdec'])/float(p['parallax'])
  v=solution();esc=42.12*np.sqrt((v[13]*(1+v[4])+.41)/ds)
  w.append(dict(release=dr,source_id=b['source_id'],**z,angle_DR4=d['sep'],AU=ds,dv=dv,vesc_proj=esc,G_ratio=d['g_ratio']))
 write('wide.csv',w);print(w[-1])
 tab=rows(SUR/'wide_local.csv');r=ref
 m=[k for k in tab if abs(float(k['parallax'])-float(r['parallax']))<.25 and np.hypot(float(k['pmra'])-float(r['pmra']),float(k['pmdec'])-float(r['pmdec']))<.5]
 print('nearby control',len(tab),len(m),[q['source_id']for q in m])
def audit():
 import hashlib
 d=SUR/'snow'
 report=d/'reports__352566383.md';a=next(r for r in rows(d/'claim-adjudication.csv') if r['tic']=='352566383')
 if a['source_sha256']!=hashlib.sha256(report.read_bytes()).hexdigest():raise ValueError('source mismatch')
 c=json.loads((d/'commits.json').read_text())
 check=next(r for r in rows(d/'host-stars.csv') if r['tic']=='352566383')
 print(c[-1]['commit']['committer']['date'],a['review_id'])
 save('prior.json',dict(commit=c[-1]['sha'],date=c[-1]['commit']['committer']['date'],sha256=a['source_sha256'],path=a['source_report'],tic=a['tic'],review_id=a['review_id'],verdict=a['physical_verdict'],catalogue=a['catalogue_status'],url='https://github.com/Snowstar38/eclipses-by-appointment/blob/'+c[-1]['sha']+'/'+a['source_report']))
if __name__=='__main__':field();audit()
