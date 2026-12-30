"""Audit of the specific R4726 event matches using the frozen local orbit."""
from predict import *
import hashlib
def main():
 d=SUR/'snow'
 r=rows(d/'release-sha256.csv')
 key='reviews/2026-12-25-edge-on-appointments/events/events.csv'
 h=next(q['sha256'] for q in r if q['file']==key)
 if h!=hashlib.sha256((d/'events.csv').read_bytes()).hexdigest():raise ValueError('catalog checksum')
 a=[(j+2,z) for j,z in enumerate(rows(d/'events.csv')) if z['tic']=='352566383']
 v=solution();t=np.array([float(q['btjd'] or q['predicted_btjd'])for i,q in a]+[4140.626])
 rs=state(v[:16],t);y,k=assigned(v,rs)
 p=apparent(rs)/(v[15]*RS)
 ref=rows(OUT/'inner.csv')
 out=[]
 for j,t0 in enumerate(t):
  num,q=a[j] if j<len(a) else ('narrative',{})
  nearest=min(ref,key=lambda r:abs(float(r['tc'])-t0));δ=(float(nearest['tc'])-t0)*1440
  out.append(dict(line=num,sector=q.get('sector',102),kind=q.get('kind','text'),used=q.get('used',''),btjd=t0,source_ppt=q.get('depth_ppt',25),identification=k[j],model_ppt=y[j]*1e3,AB=np.linalg.norm(p[j,1,:2]-p[j,0,:2]),AC=np.linalg.norm(p[j,2,:2]-p[j,0,:2]),BC=np.linalg.norm(p[j,2,:2]-p[j,1,:2]),matching_cycle=nearest['k'] if abs(δ)<60 else '',time_diff_min=δ if abs(δ)<60 else ''))
 write('catalog_events.csv',out); print(h)
if __name__=='__main__':main()
