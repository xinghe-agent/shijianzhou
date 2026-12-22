"""ARIK watershed and surveyed river reach."""
from pathlib import Path
import numpy as np
import geopandas as gpd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator
from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter
import cartopy.crs as ccrs
from pyproj import Geod, Transformer

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/"绘图/问题二"
GPKG=OUT/"地理数据/ARIK_map_layers.gpkg"
plt.rcParams.update({"font.family":"sans-serif", "font.sans-serif":["SimSun","DejaVu Sans"],"font.size":10,"axes.unicode_minus":False,"pdf.fonttype":42,"ps.fonttype":42,"axes.linewidth":.8})
PC=ccrs.PlateCarree(); UTM=ccrs.UTM(13)
trans=Transformer.from_crs(4326,32613,always_xy=True)
rev=Transformer.from_crs(32613,4326,always_xy=True)
layers={k:gpd.read_file(GPKG,layer=k) for k in ['watershed','hydrography','sensors','survey_points','thalweg','channel_habitats','transects','station']}
sx,sy=layers['station'].geometry.iloc[0].coords[0]
blue='#126999'; red='#e55129'; bank='#146886'; section='#b54c18'
fig=plt.figure(figsize=(14,5.2),facecolor='white')
a=fig.add_axes([.045,.08,.44,.86],projection=UTM)
b=fig.add_axes([.50,.08,.464,.86],projection=UTM)
for ax,key in [(a,'watershed'),(b,'channel_habitats')]:
    x0,y0,x1,y1=layers[key].to_crs(32613).total_bounds
    dx,dy=x1-x0,y1-y0
    ax.set_extent([x0-.045*dx,x1+.045*dx,y0-(.105 if ax is a else .121)*dy,y1+(.17 if ax is a else .186)*dy],crs=UTM)

def add(ax,name,**kw):
    ax.add_geometries(layers[name].geometry,crs=PC,**kw)
def grid(ax,dx,dy,small=False):
    gl=ax.gridlines(crs=PC,draw_labels=True,linewidth=.45,color='#a4a4a4',alpha=.65,linestyle=(0,(4,4)),x_inline=False,y_inline=False)
    gl.top_labels=False;gl.right_labels=small;gl.left_labels=not small
    extent=ax.get_extent(PC)
    gl.xlocator=FixedLocator(np.arange(np.floor(extent[0]/dx)*dx,extent[1]+dx,dx))
    gl.ylocator=FixedLocator(np.arange(np.floor(extent[2]/dy)*dy,extent[3]+dy,dy))
    gl.xlabel_style={'size':8 if small else 9};gl.ylabel_style={'size':8 if small else 9}
    gl.rotate_labels=False
    if dx < .001:
        gl.xformatter=LongitudeFormatter(number_format='.4f')
        gl.yformatter=LatitudeFormatter(number_format='.4f')
    return gl

def north(ax,x=.91,y=.88):
    ax.annotate('',xy=(x,y-.035),xytext=(x,y-.15),xycoords='axes fraction',arrowprops=dict(arrowstyle='-|>',lw=1.15,color='#222',mutation_scale=15))
    ax.text(x,y,'N',transform=ax.transAxes,ha='center',va='center',fontsize=11,fontfamily='DejaVu Sans')
def scale(ax,length,label,position=(.08,.08)):
    xmin,xmax,ymin,ymax=ax.get_extent(UTM);x=xmin+position[0]*(xmax-xmin);y=ymin+position[1]*(ymax-ymin)
    # UTM distance corrected to local geodesic horizontal distance.
    lon,lat=rev.transform(x,y);lon2,lat2,_=Geod(ellps='WGS84').fwd(lon,lat,90,length);xx,yy=trans.transform(lon2,lat2)
    width=np.hypot(xx-x,yy-y);tick=.012*(ymax-ymin)
    ax.plot([x,x+width],[y,y],color='black',lw=1.7,transform=UTM,zorder=20)
    for u in [x,x+width]:ax.plot([u,u],[y-tick,y+tick],color='black',lw=.8,transform=UTM,zorder=20)
    ax.text(x+width/2,y+tick*2,label,ha='center',va='bottom',transform=UTM,fontsize=9,bbox=dict(facecolor='white',edgecolor='none',pad=.5),zorder=21)
    ax.text(x,y-tick*2,'0',ha='center',va='top',transform=UTM,fontsize=8,zorder=21)
def station(ax,size=45):ax.scatter([sx],[sy],transform=PC,s=size,marker='*',c=red,edgecolors='black',linewidths=.5,zorder=12)

add(a,'watershed',facecolor='#c9e6ca',edgecolor='#26664d',linewidth=1.0,zorder=2)
add(a,'hydrography',facecolor='none',edgecolor='#3384aa',linewidth=.42,alpha=.85,zorder=3)
river=layers['hydrography'][layers['hydrography'].gnis_name.fillna('').eq('Arikaree River')]
a.add_geometries(river.geometry,crs=PC,facecolor='none',edgecolor=blue,linewidth=.95,zorder=4)
station(a,75);grid(a,.4,.2);north(a,.48,.94);scale(a,20000,'20 km',(.055,.065))
def panel_title(ax,title):
    ax.text(.026,.963,title,transform=ax.transAxes,ha='left',va='top',fontsize=11.5,zorder=35,bbox=dict(facecolor='white',edgecolor='none',pad=1.5))
panel_title(a,'(a) 研究区域与流域水系')
a.text(.033,.878,'美国 · 科罗拉多州东部',transform=a.transAxes,fontsize=11)
a.text(.22,.34,'Arikaree River',transform=a.transAxes,fontsize=12,fontfamily='DejaVu Serif',style='italic',rotation=14,color=blue)
a.annotate('ARIK 流量测站',xy=(sx,sy),xycoords=PC._as_mpl_transform(a),xytext=(-95,20),textcoords='offset points',arrowprops=dict(arrowstyle='-',lw=.7,color='#333'),fontsize=10)
ax=b
add(ax,'channel_habitats',facecolor='#7ccce1',edgecolor='none',zorder=1)
union=layers['channel_habitats'].geometry.union_all()
ax.add_geometries([union],crs=PC,facecolor='none',edgecolor=bank,linewidth=.8,zorder=3)
add(ax,'thalweg',facecolor='none',edgecolor='#1483b5',linewidth=.45,zorder=2)
add(ax,'transects',facecolor='none',edgecolor=section,linewidth=1.55,zorder=5)
station(ax,80)
panel_title(b,'(b) 研究河段与实测横断面')
grid(b,.004,.002,True);north(b,.085,.79);scale(b,100,'100 m',(.07,.085))
# Label a selection of authentic transects, not inferred cross-sections.
tr=layers['transects'].to_crs(32613)
for name in ['DSR','AP3','AP7','USR']:
    geom=tr.loc[tr.name.eq(name),'geometry'].iloc[0];x,y=geom.centroid.coords[0]
    b.annotate(name,xy=(x,y),xycoords=UTM._as_mpl_transform(b),xytext={'USR':(3,14),'AP7':(-9,16),'AP3':(-22,9),'DSR':(-22,7)}[name],textcoords='offset points',fontsize=9,color=section,bbox=dict(facecolor='white',edgecolor='none',pad=.7))
b.annotate('DSC1',xy=(sx,sy),xycoords=PC._as_mpl_transform(b),xytext=(-26,-14),textcoords='offset points',fontsize=9,color=section)
b.text(.033,.87,'河道与横断面：2017-10-25',transform=b.transAxes,fontsize=8,bbox=dict(facecolor='white',edgecolor='none',pad=2),zorder=20)

site=Line2D([],[],marker='*',markersize=11,color='none',markerfacecolor=red,markeredgecolor='#572b17',label='ARIK 流量测站')
for ax,handles in [(a,[Patch(facecolor='#c9e6ca',edgecolor='#26664d',label='NEON 集水区'),Line2D([],[],color='#3989af',lw=1,label='USGS NHD 河流水系'),site]),(b,[Line2D([],[],color=bank,lw=2,label='实测河道'),Line2D([],[],color=section,lw=1.6,label='实测横断面'),site])]:
    ax.legend(handles=handles,loc='lower right',bbox_to_anchor=(.985,.02),frameon=True,facecolor='white',edgecolor='none',framealpha=.95,fontsize=9.5,handlelength=2,labelspacing=.65)
OUT.mkdir(parents=True,exist_ok=True)
fig.savefig(OUT/'研究区域与河流测量断面分布图.png',dpi=600,facecolor='white',bbox_inches='tight',pad_inches=.055)
fig.savefig(OUT/'研究区域与河流测量断面分布图.pdf',facecolor='white',bbox_inches='tight',pad_inches=.055)
fig.savefig(OUT/'研究区域与河流测量断面分布图_预览.png',dpi=140,facecolor='white',bbox_inches='tight',pad_inches=.055)
plt.close(fig)
print('Saved PNG, vector PDF and preview to',OUT)




