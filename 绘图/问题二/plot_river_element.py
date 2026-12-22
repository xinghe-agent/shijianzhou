from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
plt.rcParams.update({'font.family':'Microsoft YaHei','mathtext.fontset':'stix','font.size':12,'axes.unicode_minus':False,'pdf.fonttype':42})
def bed(x):return 1.7*np.sin(np.pi*x/10)**.7
fig,ax=plt.subplots(figsize=(4.5,3.2))
x=np.linspace(0,10,300)
ax.plot(x,bed(x),color='black',lw=1.6)
a,b=4.5,5.4
for t in [1.4,3,7.1,8.7]:
 ax.plot([t,t],[0,bed(t)],':',color='black',lw=.65)
 ax.plot(t,bed(t),'o',color='black',ms=3)
for t in [a,b]:
 ax.plot([t,t],[0,bed(t)],color='black',lw=1.1)
 ax.plot(t,bed(t),'o',color='black',ms=3)
ax.annotate('',(4.95,1.64),(4.95,.09),arrowprops={'arrowstyle':'<->','color':'black','lw':.9})
ax.text(5.6,.88,r'$h(x)$',va='center',fontsize=15)
ax.annotate('',(b,-.17),(a,-.17),arrowprops={'arrowstyle':'<->','color':'black','lw':.9})
ax.text((a+b)/2,-.3,r'$\mathrm{d}x$',ha='center',fontsize=14)
ax.text(2.5,.58,r'$\overline{v}(x)$',ha='center',fontsize=15)
ax.text(2.5,.95,r'$\odot$',ha='center',fontsize=22)
ax.annotate('',(10.9,0),(0,0),arrowprops={'arrowstyle':'->','color':'black','lw':1})
ax.annotate('',(0,1.94),(0,0),arrowprops={'arrowstyle':'->','color':'black','lw':1})
ax.text(10.75,-.09,'$x$',fontsize=15)
ax.text(-.32,1.96,'$z$',fontsize=15)
ax.text(-.32,-.11,'$O$',fontsize=14)
ax.text(9.75,-.11,'$B$',fontsize=14)
ax.text(.2,-.3,'左岸',fontsize=11)
ax.text(8.7,-.3,'右岸',fontsize=11)
ax.set_xlim(-.43,11.12);ax.set_ylim(2.03,-.4);ax.axis('off')
for ext in ['pdf','png']:
 fig.savefig(ROOT/'论文'/'figures'/('河流断面与微元示意图.'+ext),bbox_inches='tight',pad_inches=.015,dpi=250)
