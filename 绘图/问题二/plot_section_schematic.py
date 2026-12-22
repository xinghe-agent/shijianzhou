from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'论文'/'figures'
plt.rcParams.update({'font.family':'Microsoft YaHei','mathtext.fontset':'stix','font.size':11,'axes.unicode_minus':False,'pdf.fonttype':42})
blue='#326b91'; ink='#263746'; sand='#c69358'
def finish(fig,name):
    for ext in ['pdf','png']:
        fig.savefig(OUT/(name+'.'+ext),bbox_inches='tight',pad_inches=.12,dpi=220)
    plt.close(fig)
def bed(x): return 1.7*np.sin(np.pi*x/10)**.7
fig,ax=plt.subplots(figsize=(4.5,3.6))
x=np.linspace(0,10,300); h=bed(x)
ax.fill_between(x,0,h,color='#e6f2f8');ax.plot(x,h,color=ink,lw=1.8);ax.plot([0,10],[0,0],color=blue,lw=1.4)
a,b=4.5,5.4
xx=np.linspace(a,b,30);ax.fill_between(xx,0,bed(xx),color='#91bfd4',alpha=.85)
for v in [1.4,3,4.5,5.4,7.1,8.7]:
    ax.plot([v,v],[0,bed(v)],':',color='#7c98a5',lw=.8)
    ax.plot(v,bed(v),'o',color=ink,ms=3)
ax.annotate('',(4.92,1.56),(4.92,.08),arrowprops={'arrowstyle':'<->','color':ink})
ax.text(5.55,.82,r'$h(x)$',va='center',fontsize=14)
ax.annotate('',(b,-.18),(a,-.18),arrowprops={'arrowstyle':'<->','color':ink})
ax.text((a+b)/2,-.34,r'$\mathrm{d}x$',ha='center',fontsize=14)
ax.text(2.05,.58,r'$\overline{v}(x)$',fontsize=15,color=blue)
ax.text(2.3,.92,r'$\odot$',fontsize=23,color=blue)
ax.text(1.2,2.1,'⊙ 表示水流穿出断面',fontsize=10,color=ink)
ax.annotate('',(11,0),(0,0),arrowprops={'arrowstyle':'->','color':ink})
ax.annotate('',(0,2.05),(0,0),arrowprops={'arrowstyle':'->','color':ink})
ax.text(10.8,-.12,'$x$',fontsize=14);ax.text(-.45,1.95,'$z$',fontsize=14)
ax.text(-.25,-.14,'$O$',fontsize=13);ax.text(9.7,-.15,'$B$',fontsize=14)
ax.text(.2,-.43,'左岸',fontsize=10);ax.text(8.5,-.43,'右岸',fontsize=10)
ax.set_xlim(-.5,11.2);ax.set_ylim(2.4,-.6);ax.axis('off');finish(fig,'河流断面与微元示意图')
fig,(ax,az)=plt.subplots(1,2,figsize=(10,3.6),gridspec_kw={'width_ratios':[.9,1.35]})
ax.set_title('(a) 航迹投影与法向速度',fontsize=12,pad=13)
t=np.linspace(0,1,9);px=.5+4*t;py=.5+.55*t+.13*np.sin(9*t)
ax.plot(px,py,'o-',color=blue,ms=3,lw=1,label='船舶航迹')
ax.plot([.35,4.8],[.48,1.09],'--',color='#88959c',lw=1)
for i in [2,4,6]:ax.plot([px[i],px[i]],[py[i],.5+.55*t[i]],':',color='#88959c')
ax.annotate('',(4.95,1.12),(2.4,.77),arrowprops={'arrowstyle':'->','color':ink})
ax.text(4.5,1.32,r'$\boldsymbol{e}_x$',fontsize=14)
ax.annotate('',(2.15,2.3),(2.4,.77),arrowprops={'arrowstyle':'->','color':blue,'lw':1.5})
ax.text(1.63,2.23,r'$\boldsymbol{n}$',fontsize=15,color=blue)
ax.annotate('',(3.5,2.45),(2.4,.77),arrowprops={'arrowstyle':'->','color':sand,'lw':1.5})
ax.text(3.5,2.47,r'$\boldsymbol{u}$',fontsize=14,color=sand)
ax.text(.3,.1,'左岸',fontsize=10);ax.text(4.2,.38,'右岸',fontsize=10)
ax.text(.7,2.9,r'$v_n=\boldsymbol{u}\cdot\boldsymbol{n}$',fontsize=16,color=ink)
ax.set_xlim(0,5.4);ax.set_ylim(-.1,3.35);ax.axis('off')
az.set_title('(b) 有效观测与盲区延拓',fontsize=12,pad=13)
x=np.linspace(0,10,300);h=bed(x)
az.fill_between(x,0,h,color='#f2e8d9')
a,b=1.5,8.5;xx=np.linspace(a,b,180);hh=bed(xx);lo=.23*hh;hi=.74*hh
az.fill_between(xx,lo,hi,color='#d8eaf3')
az.plot(x,h,color=ink,lw=1.8);az.plot([0,10],[0,0],color=blue,lw=1.3)
az.plot(xx,lo,'--',color=blue,lw=1);az.plot(xx,hi,'--',color=blue,lw=1)
for v in np.linspace(a,b,8):
    az.plot([v,v],[.23*bed(v),.74*bed(v)],color='#9ab9ca',lw=.6)
    az.scatter([v]*4,np.linspace(.23,.74,4)*bed(v),s=9,color=blue,zorder=3)
for v in [a,b]:az.plot([v,v],[0,bed(v)],':',color=sand)
az.text(5,.16,'表层：恒速延拓',ha='center',fontsize=10)
az.text(5,.83,'有效观测带',ha='center',fontsize=11,bbox={'facecolor':'#d8eaf3','edgecolor':'none','pad':2})
az.text(5,1.48,'近底：线性衰减至零',ha='center',fontsize=10)
az.text(.72,.48,'岸边\n盲区',ha='center',fontsize=9);az.text(9.28,.48,'岸边\n盲区',ha='center',fontsize=9)
az.text(1.4,-.13,'$x_L$',fontsize=12);az.text(8.4,-.13,'$x_R$',fontsize=12)
az.text(0,-.13,'$0$',fontsize=12);az.text(10,-.13,'$B$',fontsize=12)
az.text(5,2.02,'示意图，非实测断面；各区面积不代表实测比例',ha='center',fontsize=9,color='#657780')
az.set_xlim(-.3,10.5);az.set_ylim(2.25,-.3);az.axis('off')
fig.subplots_adjust(wspace=.12);finish(fig,'ADCP航迹与盲区示意图')
