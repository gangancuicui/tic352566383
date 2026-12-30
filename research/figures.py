"""Rebuild publication figures without network access."""
from predict import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker as tick
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import binned_statistic
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11.5,'axes.labelsize':10,
 'legend.fontsize':8.6,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,
 'xtick.labelsize':9,'ytick.labelsize':9,'axes.titleweight':'bold','axes.titlelocation':'left',
 'axes.edgecolor':'#93a4b1','text.color':'#132e40','axes.labelcolor':'#20394d','xtick.color':'#38556a','ytick.color':'#38556a',
 'pdf.fonttype':42,'mathtext.fontset':'dejavusans','lines.linewidth':1.65,'legend.frameon':False})
DARK='#102f46';TEAL='#007e79';RUST='#c45621';AZ='#4474ae';SIL='#b8c5d3';GOLD='#df9e28';PLUM='#745988'
figdir=ROOT/'submission';images=OUT/'figs'
images.mkdir(exist_ok=True)
def data(name):return rows(OUT/(name+'.csv'))
def g(ax):
 ax.grid(axis='y',color='#dbe2e6',linewidth=.6);ax.set_axisbelow(True)
def savefig(f,name):
 f.savefig(figdir/(name+'.pdf'),bbox_inches='tight',pad_inches=.07)
 f.savefig(images/(name+'.png'),dpi=174,bbox_inches='tight',pad_inches=.07)
 plt.close(f)
def panel(ax,txt):
 ax.set_title(txt,pad=7);g(ax)
def overview():
 f=plt.figure(figsize=(9.1,5.2),layout='constrained')
 grid=f.add_gridspec(2,3,height_ratios=[1.08,1]);ax=f.add_subplot(grid[0,:]);panel(ax,'Primary eclipses switch on and off')
 z=[r for r in data('inner_history') if r['secondary']=='0']
 t=2014.933+col(z,'btjd')/365.25
 dep=100*col(z,'depth')
 ax.plot(t,dep,color=TEAL,label='Predicted central loss',lw=1.8)
 a=[r for r in data('year_holdout') if r['secondary']=='0' and abs(float(r['dt_h']))<1.05]
 ax.scatter(2014.933+col(a,'btjd')/365.25,col(a,'loss')*100,facecolor='white',edgecolor=AZ,s=21,label='Near-centre survey measurements',zorder=5)
 for i,(s,tc) in enumerate([(13,1671),(27,2047),(67,3141),(94,3867),(101,4110)]):
  a=[r for r in data('inner') if int(r['sector'])==s]
  h=100*np.median(col(a,'depth')) if s<94 else 0.
  if a:tc=np.median(col(a,'tc'))
  q=2014.933+tc/365.25;ax.scatter(q,h,s=45,marker='D',color=RUST,zorder=6)
  ax.annotate('S'+str(s) if i!=4 else 'S101–103',(q,h),xytext=[(-16,9),(11,10),(12,8),(-8,12),(0,28)][i],textcoords='offset points',ha='center',fontsize=8.4,color=RUST)
 ax.set(ylabel='Light loss (%)',xlim=(2009.8,2027.35),ylim=(-5.8,14.5),xticks=np.arange(2010,2027,2))
 ax.legend(loc='lower center',ncol=2,handlelength=2,borderaxespad=.1)
 d=data('photofit')
 for j,(s,txt) in enumerate([(13,'2019   /   S13'),(27,'2020   /   S27'),(67,'2023   /   S67')]):
  ax=f.add_subplot(grid[1,j]);panel(ax,txt)
  for n in np.unique(col([q for q in d if int(q['sector'])==s and int(q['sequence'])<11],'sequence',int)):
   a=[r for r in d if int(r['sequence'])==n]
   tx=float(data('inner')[n]['tc']);hours=(col(a,'btjd')-tx)*24
   ax.scatter(hours,100*(1-col(a,'loss')),s=10,color=AZ,alpha=.52,edgecolors='none')
   for part in np.split(np.arange(len(hours)),np.where(np.diff(hours)>.65)[0]+1):ax.plot(hours[part],100*(1-col(a,'model')[part]),color=TEAL,lw=1.2,alpha=.78)
  ax.set(xlim=(-3.55,3.55),ylim=(88.4,101.7),xticks=[-3,0,3],yticks=[90,95,100],xlabel='Hours from measured centre')
  if j==0:ax.set_ylabel('Relative flux (%)')
 savefig(f,'overview')
def outer():
 f,axs=plt.subplots(2,2,figsize=(9.2,5.55),layout='constrained')
 a=data('outer_curves');r=data('outer_methods')
 for i,(ax,lab,title,L)in enumerate(zip(axs.ravel(),['C_A94','C_B101','C_A101','A_C102'],['S94   ·   C crosses A','S101   ·   C crosses B','S101   ·   C crosses A','S102   ·   A occults C'],[8.2,5.7,6.1,8.9])):
  rr=next(q for q in r if q['event']==lab and q['product']=='SAP' and q['degree']=='2')
  z=[q for q in a if q['event']==lab];dt=col(z,'dt_h');y=col(z,'norm')
  ax.scatter(dt,100*y,color=SIL,alpha=.72,s=7,edgecolors='none')
  bins=np.arange(-L,L+.01,.35 if i!=1 else .29)
  med=binned_statistic(dt,100*y,bins=bins,statistic='median')[0]
  ax.scatter((bins[1:]+bins[:-1])/2,med,s=12,color=DARK,zorder=3)
  ax.plot(dt,100*(1-col(z,'predicted')),color=RUST if i<2 else TEAL,lw=1.8)
  panel(ax,title)
  ax.set(xlim=(-L,L),xlabel='Hours from model centre' if i>1 else None,ylabel='Relative flux (%)' if i%2==0 else None)
  ax.set_ylim([(78,102.5),(98.7,100.72),(81.,102.2),(96.7,101.)][i])
  ax.text(.035,.06,['Flagged SAP','Withheld','In fit','In fit'][i],transform=ax.transAxes,fontsize=8.6,color=RUST if i<2 else TEAL,weight='bold')
  ax.text(.97,.06,'{:.2f}%'.format(float(rr['depth'])*100),transform=ax.transAxes,fontsize=9,ha='right')
 savefig(f,'outer')
def pixels():
 a=data('pixel_maps');met=data('pixels'); f=plt.figure(figsize=(9.25,5.25),layout='constrained');gs=f.add_gridspec(2,4,height_ratios=[1.,1.08])
 for i,(name,title) in enumerate(zip(['C_A94','C_B101','C_A101','A_C102'],['S94   /   C–A','S101   /   C–B','S101   /   C–A','S102   /   A–C'])):
  ax=f.add_subplot(gs[0,i]);z=[r for r in a if r['event']==name];b=next(r for r in met if r['event']==name)
  yy=col(z,'signal').reshape(5,5);ax.imshow(yy/yy.max(),origin='lower',cmap='viridis',interpolation='nearest',vmin=-.10,vmax=1.)
  ax.plot(float(b['x']),float(b['y']),'+',color='white',ms=12,mew=1.5);ax.plot(float(b['cx']),float(b['cy']),'o',color=RUST,ms=11,mec='#fa6846',mew=1.6,mfc='none')
  ax.text(.04,.06,'Δ = %.2f pix'%float(b['offset']),color='white',transform=ax.transAxes,fontsize=9)
  ax.set(xticks=[],yticks=[]);ax.set_title(title)
 ax=f.add_subplot(gs[1,:2]);panel(ax,'Fixed-position test in sector 101')
 q=data('spatial_controls');main=q[0];ctl=q[1:];other=max(ctl,key=lambda r:float(r['sap']))
 ax.scatter(100*col(ctl,'sap'),100*col(ctl,'depth'),s=12,color=AZ,alpha=.56,edgecolor='none')
 for z,h,c,off in [(main,'BTJD 4108.94',RUST,(-83,-4)),(other,'BTJD 4112.26',PLUM,(-69,12))]:
  xx=100*float(z['sap']);yy=100*float(z['depth'])
  ax.scatter(xx,yy,s=40,color=c);ax.annotate(h,(xx,yy),xytext=off,textcoords='offset points',color=c,fontsize=8.5,weight='bold')
 ax.set(xlabel='SAP template depth (%)',ylabel='Spatial template (%)',ylim=(-.25,.72))
 ax=f.add_subplot(gs[1,2:]);panel(ax,'Changing background in sector 94')
 q=[r for r in data('outer_curves') if r['event']=='C_A94'];dt=col(q,'dt_h')
 for arr,label,c in [(col(q,'SAP'),'Target',DARK),(col(q,'neighbor'),'Neighbour',TEAL)]:
  ax.plot(dt,arr/np.median(arr[dt<-5]),color=c,lw=.9,label=label)
 ax.set(xlabel='Hours from model centre',ylabel='Relative SAP',xlim=(-8,8),ylim=(.79,1.035))
 ax.legend(loc='lower center',ncol=2)
 savefig(f,'localization')
def clocks():
 f,axs=plt.subplots(2,2,figsize=(9.15,5.5),layout='constrained')
 a=data('timing');ax=axs[0,0];panel(ax,'Timing relative to a linear ephemeris')
 for typ,offset,cl,mark in [('primary',0,TEAL,'o'),('secondary',.2,AZ,'^')]:
  q=[r for r in a if r['tag']==typ];t=np.arange(len(q))+offset
  ax.errorbar(t,col(q,'oc_min'),yerr=col(q,'err_min'),ls='none',ms=4,fmt=mark,color=cl,label=typ.title())
  ax.scatter(t,col(q,'oc_min')-col(q,'residual_min'),c=RUST,marker='_',s=62,zorder=5)
 ax.set(xticks=[0,3,4,6,7,10],xticklabels=['0','3','55','57','211','214'],xlabel='Inner cycle (gaps compressed)',ylabel='O−C (min)',ylim=(-60,73));ax.legend(ncol=2,loc='upper left')
 for ax,n,xx,yy,xlab,ylab,title in [(axs[0,1],'astrometry','orbital','residual','Orbit shift (mas)','Shift + residual (mas)','Gaia along-scan displacements'),(axs[1,0],'velocity','predicted','rv','Model velocity (km s$^{-1}$)','Measured (km s$^{-1}$)','Gaia radial velocities')]:
  q=data(n);x=col(q,xx);y=col(q,yy)
  if n=='astrometry':y+=x
  v=np.max(abs(np.r_[x,y]))*1.08
  ax.plot([-v,v],[-v,v],color=RUST,lw=1.2)
  if n=='velocity':ax.errorbar(x,y,yerr=col(q,'sigma'),fmt='none',lw=.65,ecolor=SIL)
  ax.scatter(x,y,s=15,color=TEAL,alpha=.78,edgecolor='none')
  panel(ax,title);ax.set(xlabel=xlab,ylabel=ylab,xlim=(-v,v),ylim=(-v,v))
 ax=axs[1,1];q=[r for r in data('lines') if r['line']=='stack'];panel(ax,'Ca II profiles in held-out visits')
 ax.scatter(col(q,'cv_rms')*1e3,np.arange(len(q)),color=[AZ,AZ,AZ,PLUM,TEAL,TEAL],s=38)
 ax.set(yticks=np.arange(6),yticklabels=['Static','Outer','Inner','Reversed','Both free','Both fixed'],xlim=(96,127),xlabel='Residual rms (ppt)');ax.invert_yaxis();ax.grid(False)
 savefig(f,'clocks')

def survey():
 f,axs=plt.subplots(2,2,figsize=(9.1,5.4),layout='constrained')
 a=data('visits');h=data('outer_history')
 for j,(ax,mid,txt) in enumerate(zip(axs.ravel(),[726.78,1290.42,4029.42,4271.28],['04 Dec 2016  ·  V','20 Jun 2018  ·  g','20 Dec 2025  ·  g','18 Aug 2026  ·  g'])):
  c=float(min(h,key=lambda r:abs(float(r['btjd'])-mid))['btjd']);ts=c+np.linspace(-.40,.4,221)
  for model in ['hot','cool','main']:
   v=solution(model);y=losses(v,state(v[:16],ts))['ConA']
   ax.plot((ts-c)*24,100*y,color=TEAL if model=='main' else SIL,lw=1.9 if model=='main' else .98,ls='-' if model=='main' else '--')
  for name,cl,m,off in [('AS',RUST,'o',-.10),('ASdiff',PLUM,'s',.10)]:
   b=[r for r in a if r['source']==name and abs(float(r['btjd'])-mid)<.41]
   ax.errorbar((col(b,'btjd')-c)*24+off,col(b,'loss')*100,yerr=col(b,'se')*100,fmt=m,mfc=cl if name=='AS' else 'white',ms=5,ecolor=cl,capsize=2,color=cl,zorder=5,label='Direct' if name=='AS' else 'Difference')
  panel(ax,txt);ax.set(xlim=(-9,9),ylim=(-2.,23.),xticks=np.arange(-8,9,4),xlabel='Hours from model centre' if j>1 else None,ylabel='Loss (%)' if j%2==0 else None)
  if j==0:ax.legend(loc='upper right',handletextpad=.2)
 savefig(f,'survey')
def tests():
 f,axs=plt.subplots(2,2,figsize=(9.2,5.55),layout='constrained')
 q=[r for r in data('year_holdout')if r['secondary']=='0']
 ax=axs[0,0];panel(ax,'External primary windows')
 ax.plot([-4,14],[-4,14],color=SIL)
 for t,c,m in [('AS',TEAL,'o'),('Gaia',RUST,'s'),('neowise',AZ,'^'),('allwise',PLUM,'D')]:
  a=[r for r in q if r['source']==t]
  if a:ax.scatter(col(a,'frozen')*100,col(a,'loss')*100,marker=m,s=19,alpha=.76,c=c,label={'AS':'ASAS-SN','Gaia':'Gaia','neowise':'NEOWISE','allwise':'AllWISE'}[t])
 ax.set(xlabel='Predicted loss (%)',ylabel='Measured loss (%)',xlim=(-.8,12.2),ylim=(-7.,14.2));ax.legend(loc='lower right',ncol=2,columnspacing=.6,handletextpad=.1,fontsize=7.7)
 ax=axs[0,1];panel(ax,'Annual holdout by primary event')
 z=[r for r in data('same_type') if r['data']=='all' and r['secondary']=='0']
 ax.barh(np.arange(len(z)),col(z,'rms')*100,color=[TEAL,SIL,SIL,AZ,SIL,SIL],height=.65)
 ax.set(yticks=np.arange(len(z)),yticklabels=['Orbit','No loss','Fixed chord','9.06 yr','4.53 yr','18.11 yr'],xlabel='Rms error (percentage points)');ax.invert_yaxis();ax.grid(False)
 ax=axs[1,0];panel(ax,'Empirical period scan')
 z=data('period_scan');ax.plot(col(z,'period'),100*col(z,'rms'),color=AZ,lw=1.4)
 ax.axvline(9.056,ls='--',lw=1,color=RUST);ax.set(xlabel='Harmonic period (yr)',ylabel='In-sample rms (pp)',xlim=(3,20),xticks=[3,6,9,12,15,18])
 ax=axs[1,1];panel(ax,'Shifted outer-event clocks')
 z=data('time_shifts');ax.scatter(col(z[1:],'dt'),col(z[1:],'gain')*100,s=3,c=TEAL,alpha=.45);ax.scatter([0],[100*float(z[0]['gain'])],marker='D',color=RUST,s=30)
 ax.set(xlabel='Applied shift (days)',ylabel='Reduction in SSE × 100',xlim=(-41,41));ax.axhline(0,lw=.7,color=SIL)
 savefig(f,'tests')
def archives():
 f,axs=plt.subplots(2,2,figsize=(9.1,5.45),layout='constrained')
 ax=axs[0,0];panel(ax,'SPHEREx aperture fluxes')
 a=[r for r in data('spx_photometry') if r['strict']=='1']
 for i,c in enumerate([AZ,TEAL,RUST,PLUM,GOLD,DARK]):
  q=[r for r in a if r['band']=='D'+str(i+1)];ax.scatter(col(q,'um'),col(q,'mJy25'),s=6,color=c,alpha=.67)
 ax.set(xlabel='Wavelength (µm)',ylabel='Aperture flux (mJy)',yscale='log');ax.yaxis.set_major_formatter(tick.FormatStrFormatter('%.0f'))
 ax=axs[0,1];panel(ax,'SPHEREx separation test')
 for key,lim,c,label in [('dAB',1.292,TEAL,'A–B'),('dAC',1.411,RUST,'A–C')]:
  q=data('spx_photometry');t=col(q,'btjd');d=col(q,key)/lim
  ax.scatter(t,d,s=6,c=c,alpha=.68,label=label)
 ax.axhline(1,color=DARK,ls='--',lw=.9);ax.set(yscale='log',xlabel='BTJD',ylabel='Separation / sum of radii',ylim=(.7,120));ax.legend(ncol=2,loc='upper left')
 ax=axs[1,0];panel(ax,'DASCH historical exposures')
 a=[r for r in data('plate_comparison') if 'atlas' in r['ref']]
 m=col(a,'main')>.035
 ax.scatter(2014.933+col(a,'t')[~m]/365.25,col(a,'dm')[~m],s=4,color=SIL,alpha=.62)
 ax.scatter(2014.933+col(a,'t')[m]/365.25,col(a,'dm')[m],s=20,edgecolor=RUST,facecolor='none')
 ax.set(xlabel='Year',ylabel='Magnitude residual',ylim=(.72,-.72))
 ax=axs[1,1];panel(ax,'Numerical stability')
 a=data('whfast_0.16');yr=col(a,'year')/1000
 for k,c,label in [('e1',TEAL,'Inner'),('e2',AZ,'Outer')]:
  bins=np.arange(101);mn=binned_statistic(yr,col(a,k),statistic='min',bins=bins)[0];mx=binned_statistic(yr,col(a,k),statistic='max',bins=bins)[0]
  ax.fill_between(bins[:-1]+.5,mn,mx,color=c,label=label)
 ax.set(xlabel='Integration time (kyr)',ylabel='Eccentricity',ylim=(-.02,.307),xlim=(0,100));ax.legend(loc='center',ncol=2)
 savefig(f,'archives')
if __name__=='__main__':
 overview();outer();pixels();clocks();survey();tests();archives()


