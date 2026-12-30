"""Historical plates. All clocks are archival. The joint model is never adjusted on plates."""
from predict import *
from collections import Counter
def dr7(key):return list(csv.DictReader(json.loads((SUR/(key+'.json')).read_text(encoding='utf8'))))
def clock(hjd):
 yr=2000+(hjd-2451545)/365.25
 return hjd-2457000+np.interp(yr,[1880,1890,1900,1910,1920,1930,1940,1950,1960,1970,1980,1990,2000],[-5,-6,-3,10,21,24,24,29,33,40,51,57,64])/86400
def series(cat,info):
 a=[]
 for r in dr7(cat):
  if not r['magcal_magdep']:continue
  key=(r['series'],r['plate_number'],r['mosaic_number'],r['solution_number'])
  e=info.get(key,{})
  dur=float(e.get('exptime') or -1);acc=float(r['time_accuracy_days'] or 1000)
  m=float(r['magcal_magdep']);sig=float(r['magcal_local_rms'] or 'nan')
  a.append(dict(series=key[0],plate=key[1],solution=key[3],hjd=float(r['date_jd']),t=clock(float(r['date_jd'])),exptime=dur,acc=acc,mag=m,sigma=sig,lim=float(r['limiting_mag_local'] or '-1'),flag=int(r['reject_flag']),quality=int(r['reject_flag']=='0' and 0<dur<=150 and acc<=.01)))
 for sid in sorted(set(r['series'] for r in a)):
  q=[r['mag'] for r in a if r['series']==sid and r['quality']]
  for r in a:
   if r['series']!=sid:continue
   r.update(dm=r['mag']-np.median(q) if q else '',keep=int(len(q)>=10 and r['quality'] and r['lim']>np.median(q)+.45))
 return a
def model(v,tt,dur,step=0):
 x=v[:16];g=((np.arange(13)+.5)/13-.5)
 times=tt[:,None]+dur[:,None]*g/1440
 pred=losses(v,state(x,times.ravel(),step))
 total=sum(pred.values()).reshape(times.shape)
 return -2.5*np.log10(1-total.mean(axis=1))
def main():
 info={(r['series'],r['platenum'],r['mosnum'],r['solnum']):r for r in dr7('dasch_exps') if r['solnum']!='-1'}
 scores=[];data=[];refs=[]
 for p in sorted(SUR.glob('control*.json')):
  a=series(p.stem,info)
  refs.extend(dict(name=p.stem,**r) for r in a if r['keep'])
 if refs:write('plate_controls.csv',refs)
 for key in ['plate_atlas_0','plate_apass_0']:
  a=series(key,info);use=[r for r in a if r['keep']]
  print(key,len(a),len(use),len(refs),flush=True)
  if not use:raise ValueError('no historical data')
  t=col(use,'t');m=col(use,'dm');exp=col(use,'exptime')
  for r in a:
   q=[x['dm'] for x in refs if x['series']==r['series'] and x['plate']==r['plate']]
   r.update(n_controls=len(q),ctrl=np.median(q) if q else '')
  write(key+'.csv',a)
  pred={}
  for tag in ['main','hot','cool','mirror','lowG','highG']:
   p=model(solution(tag),t,exp)
   pred[tag]=p
   keep=p>.035
   scores.append(dict(dataset=key,tag=tag,n=len(t),start=float(t.min()),end=float(t.max()),scatter=mad(m),flat=rms(m),rms=rms(m-p),deeper=keep.sum(),mean_expected=np.mean(p[keep]) if keep.any() else '',mean_observed=np.mean(m[keep]) if keep.any() else '',gain=sum(m*m-(m-p)**2)))
  print(scores[-6],flush=True)
  for j,r in enumerate(use):
   samples=np.array([y[j]for y in pred.values()])
   data.append(dict(ref=key,**r,**{k:v[j] for k,v in pred.items()},range_mag=np.ptp(samples),n_models=sum(samples>.035)))
 write('plate_comparison.csv',data);write('plate_results.csv',scores)
if __name__=='__main__':main()
