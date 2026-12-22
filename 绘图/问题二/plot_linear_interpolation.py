from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.tri as tri
import numpy as np
root=Path(__file__).resolve().parents[2]
plt.rcParams.update({'font.family':'Microsoft YaHei','mathtext.fontset':'stix','font.size':12,'pdf.fonttype':42,'axes.unicode_minus':False})
x=np.array([0,2,4,6,8,10,1,3,5,7,9,2,4,6,8,4,6])
z=np.array([0,0,0,0,0,0,.6,.7,.7,.7,.6,1.1,1.3,1.3,1.1,1.7,1.7])
t=tri.Triangulation(x,z)
fig,ax=plt.subplots(figsize=(4.5,3.2))
ax.triplot(t,color='black',lw=.65)
ax.scatter(x,z,s=17,color='black',zorder=3)
ids=[7,8,12]
ax.plot(np.r_[x[ids],x[ids[0]]],np.r_[z[ids],z[ids[0]]],color='black',lw=1.9)
for i,lab,dx,dz in [(7,r'$P_1$',-.75,-.13),(8,r'$P_2$',.15,-.13),(12,r'$P_3$',-.72,.2)]:
 ax.text(x[i]+dx,z[i]+dz,lab,fontsize=14,color='black',bbox={'facecolor':'white','edgecolor':'none','pad':.4})
ax.scatter([4],[.91],s=32,facecolors='white',edgecolors='black',linewidths=1.2,zorder=5)
ax.annotate(r'$P(x,z)$',xy=(4.12,.93),xytext=(7.15,1.55),arrowprops={'arrowstyle':'->','color':'black','lw':.9},color='black',fontsize=14,bbox={'facecolor':'white','edgecolor':'none','pad':.5})
ax.annotate('',(10.8,0),(0,0),arrowprops={'arrowstyle':'->','color':'black','lw':1})
ax.annotate('',(0,1.95),(0,0),arrowprops={'arrowstyle':'->','color':'black','lw':1})
ax.text(10.7,-.09,'$x$',fontsize=15);ax.text(-.35,1.99,'$z$',fontsize=15)
ax.text(-.4,-.09,'$O$',fontsize=14)
ax.set_xlim(-.45,11.15);ax.set_ylim(2.04,-.18);ax.axis('off')
for ext in ['pdf','png']:
 fig.savefig(root/'论文'/'figures'/('二维线性插值示意图.'+ext),bbox_inches='tight',pad_inches=.015,dpi=250)
