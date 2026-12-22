from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch

OUT = Path(__file__).resolve().parent
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix',
                     'font.size': 19, 'pdf.fonttype': 42, 'savefig.facecolor': 'white'})
fig = plt.figure(figsize=(10, 7), facecolor='white')
ax = fig.add_axes([.035, .035, .93, .93])
ax.set(xlim=(-.65, 10.2), ylim=(-.55, 6.9), aspect='equal')
ax.axis('off')
red, blue, ink = '#B32629', '#365E83', '#111111'

def arrow(a, b, color=ink, lw=2, ms=19):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle='-|>', mutation_scale=ms,
                  linewidth=lw, color=color, shrinkA=0, shrinkB=0, zorder=5))

arrow((0,0),(9.8,0),lw=2.6,ms=25)
arrow((0,0),(0,6.65),lw=2.6,ms=25)
ax.text(-.26,-.34,r'$O$',fontsize=26)
ax.text(9.85,-.16,r'$x$',fontsize=28)
ax.text(-.27,6.68,r'$y$',fontsize=28)

def boundary(t):
    r = 1 + .10*np.sin(3*t+.35) + .05*np.cos(5*t)
    return np.array([4.65+3.65*r*np.cos(t), 3.18+2.35*r*np.sin(t)])

t=np.linspace(0,2*np.pi,800)
ax.add_patch(Polygon(boundary(t).T,closed=True,facecolor='#F4F4F3',
                     edgecolor=red,lw=2.3,zorder=1))
for tt in [.30,2.85,4.30]:
    arrow(boundary(tt-.055),boundary(tt+.055),color=red,lw=2.1,ms=19)
ax.text(2.8,3.25,r'$D$',fontsize=36)
ax.text(4.25,5.8,r'$\Gamma=\partial D$',fontsize=25,ha='center')
for ext in ['png','pdf','svg']:
    fig.savefig(OUT / f'格林公式示意图.{ext}',dpi=320,bbox_inches='tight',pad_inches=.16)
plt.close(fig)
