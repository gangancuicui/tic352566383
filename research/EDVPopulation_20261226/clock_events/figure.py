"""Visual check of the cadence gap, event shifts, and branch-local response."""
from audit_clock import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
font=Path('C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':FontProperties(fname=font).get_name() if font.exists() else 'Noto Sans CJK SC','font.size':10,'axes.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'axes.unicode_minus':False,'axes.edgecolor':'#bdced7','text.color':'#10304a','axes.labelcolor':'#345369','axes.titlecolor':'#10304a','xtick.color':'#486377','ytick.color':'#486377','legend.fontsize':9.2,'legend.frameon':False,'axes.axisbelow':True,'grid.color':'#e6edf2','grid.linewidth':.7,'pdf.fonttype':42,'figure.facecolor':'white','axes.facecolor':'white'})
C=['#0c6284','#bf602b','#198474','#80529d','#748899']
def plot():
    f,((a,b),(c,d))=plt.subplots(2,2,figsize=(12.7,8))
    f.subplots_adjust(left=.081,right=.971,top=.807,bottom=.112,hspace=.56,wspace=.274)
    f.text(.036,.93,'TIC 352566383   /   外食时刻与三体模型',fontsize=18,weight='bold')
    z=[x for x in readtab(D/'centres.csv') if x['selection']=='all']
    source='JPL TESS 星历' if basis=='tess' else '地心近似对照'
    f.text(.037,.885,f"按{source}校时后，S101 的浅食、深食分别后移 {float(z[1]['fitted_delta_s']):.1f}、{float(z[2]['fitted_delta_s']):.1f} 秒。S102 的外食提前 {-float(z[3]['fitted_delta_s']):.1f} 秒。",fontsize=10.4,color='#426177')
    f.add_artist(Line2D([.036,.977],[.86,.86],transform=f.transFigure,lw=1,color='#d5e2e8'))
    def init(ax,title,x,y):
        ax.set_title(title,loc='left',weight='bold',fontsize=11.7,pad=10);ax.set_xlabel(x);ax.set_ylabel(y);ax.grid(axis='y')
    init(a,'A    三个相邻扇区的改正量','QLP 时刻（BTJD）','目标方向时刻 − QLP（秒）')
    for i,s in enumerate([101,102,103]):
        q=frame(s)
        a.scatter(q['qlp'],q['add'],s=.44,color=C[i],lw=0,rasterized=True)
        k=len(q['add'])//2
        a.text(q['qlp'][k]-4.4,q['add'][k]+28,'S'+str(s),fontsize=9.6,color=C[i],weight='bold')
    a.axhline(0,color='#607e91',lw=.8)
    a.scatter([float(r['raw_btjd']) for r in z[1:]],[float(r['raw_delta_s'])for r in z[1:]],color='#b84451',s=38,edgecolors='white',zorder=5,label='外食中心')
    a.set_ylim(-78,203);a.legend(loc='lower right')
    init(b,'B    S102 切图比 QLP 多 62 帧，均在食前','未加方向光时的 TDB（JD − 2457000）','数据产品')
    q=frame(102);raw=q['raw'];miss=np.setdiff1d(np.arange(len(raw)),q['idx'])
    for i,j in enumerate([q['idx'],np.arange(len(raw))]):
        t=raw[j];m=(t>4138.95)&(t<4141.18);b.vlines(t[m],i-.145,i+.145,color=C[i],lw=.95)
    b.set_xlim(4138.95,4141.18);b.set_ylim(-.6,1.65);b.ticklabel_format(axis='x',useOffset=False)
    b.axvspan(raw[miss[0]],raw[miss[-1]],color='#efbc7a',alpha=.35)
    p=[float(x['target_template_btjd']) for x in readtab(D/'contacts.csv') if x['event']=='A_C102' and x['point'] in ['T1','T4']]
    b.axvspan(*np.interp(p,q['cut_target'],q['raw']),color='#c7e7df',alpha=.6)
    b.set_xticks([4139.,4139.5,4140.,4140.5,4141.]);b.set_yticks([0,1],['QLP','切图'])
    b.text(raw[miss[0]]-.048,1.34,'仅切图',color='#95511e');b.text(4140.49,1.34,'A 遮 C',color='#145d59')
    init(c,'C    外食时差随模型重拟合而变化','事件','实测 − 预测（分钟）')
    for j,(key,label) in enumerate([('old_OC_min','原时钟与原解'),('fixed_OC_min','仅改时'),('new_OC_min','改时并重拟合')]):
        c.bar(np.arange(4)+(j-1)*.234,[float(r[key])for r in z],width=.222,color=[C[4],C[1],C[0]][j],label=label)
    c.axhline(0,color='#607e91',lw=.7);c.set_xticks(np.arange(4),['S94\nC 遮 A','S101\nC 遮 B','S101\nC 遮 A','S102\nA 遮 C'])
    c.set_ylim(-13.5,5.7);c.legend(loc='upper left',ncol=3,fontsize=8.6,columnspacing=1.2)
    init(d,'D    S101 深食对时钟最敏感','光度窗口','模型残差 RMS（千分比）')
    models=readtab(D/'models.csv')[:3]
    for j,r in enumerate(models):
        d.bar(np.arange(4)+(j-1)*.234,[float(r[k])for k in ['rms_pri_ppt','rms_sec_ppt','rms101_ppt','rms102_ppt']],width=.222,color=[C[4],C[1],C[0]][j])
    d.set_xticks(np.arange(4),['内主食','内次食','S101 深食','S102 外食']);d.set_ylim(0,2.67)
    d.text(2.03,2.33,' → '.join(f"{float(r['rms101_ppt']):.2f}" for r in models),ha='center',color=C[0],weight='bold')
    f.text(.037,.021,'B 中两行共缺的时段为原始观测空档。C、D 颜色相同。S94 全部带质量标记，S94 与 S101 浅食均未用于三体拟合。',fontsize=8.8,color='#476476')
    f.savefig(D/'clock_events.png',dpi=163);f.savefig(D/'clock_events.pdf',metadata={'CreationDate':None,'ModDate':None});plt.close(f)
if __name__=='__main__':plot()

