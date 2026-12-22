"""ARIK terrain. Mapzen Terrain Tiles, https://registry.opendata.aws/terrain-tiles/"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import numpy as np, requests, geopandas as gpd
from PIL import Image
from scipy.ndimage import map_coordinates, gaussian_filter
from pyproj import Transformer
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle,ConnectionPatch
from matplotlib.lines import Line2D
import shapely
out=Path(__file__).resolve().parents[1]/'绘图/问题二'
cache=out/'地理数据/Mapzen'
cache.mkdir(exist_ok=True)
def read(k):
    return gpd.read_file(out/'地理数据/ARIK_map_layers.gpkg',layer=k).to_crs(32613)
area=read('watershed')
site=read('station').geometry.iloc[0]
mx,my=site.x,site.y
def tile(k):
    z,i,j=k
    p=cache/f'{z}_{i}_{j}.png'
    if not p.exists():
        for host in ['s3.amazonaws.com/elevation-tiles-prod','elevation-tiles-prod.s3.amazonaws.com','s3.amazonaws.com/elevation-tiles-prod']:
            try:
                r=requests.get(f'https://{host}/terrarium/{z}/{i}/{j}.png',timeout=18)
                r.raise_for_status()
                Image.open(BytesIO(r.content)).verify()
                p.write_bytes(r.content)
                break
            except Exception:
                if host=='elevation-tiles-prod.s3.amazonaws.com': print('retry',k)
    rgb=np.asarray(Image.open(p),dtype='f')
    return rgb[:,:,0]*256+rgb[:,:,1]+rgb[:,:,2]/256-32768
def dem(box,z,step):
    l,b,r,t=box
    x=np.arange(l,r,step); y=np.arange(t,b,-step)
    xx,yy=np.meshgrid(x,y)
    X,Y=Transformer.from_crs(32613,3857,always_xy=True).transform(xx,yy)
    u=(1+X/20037508.342789244)*128*2**z-.5
    v=(1-Y/20037508.342789244)*128*2**z-.5
    I=range(int(u.min()//256),int((u.max()+1)//256)+1)
    J=range(int(v.min()//256),int((v.max()+1)//256)+1)
    keys=[(z,i,j) for j in J for i in I]
    with ThreadPoolExecutor(8) as pool:
        tiles=dict(zip(keys,pool.map(tile,keys)))
    arr=np.block([[tiles[z,i,j] for i in I] for j in J])
    return map_coordinates(arr,[v-256*J.start,u-256*I.start],order=1),x,y
l,b,r,t=area.total_bounds
overview=(l-2400,b-2800,r+2400,t+3600)
detail=(mx-2400,my-1490,mx+1700,my+1470)
A=dem(overview,11,55)
B=dem(detail,14,6)

plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'axes.unicode_minus':False,'pdf.fonttype':42,'font.size':10,'axes.linewidth':.85})
cmap=LinearSegmentedColormap.from_list('relief',['#15155c','#1542c4','#008de0','#00d9a9','#58df55','#c7eb63','#f9edac','#ba945e','#87624a','#cbb099','#fffdf7'])
def render(ax,grid,sigma,clip=False):
    Z,x,y=grid
    dx=x[1]-x[0]
    z=gaussian_filter(Z,.45)
    rel=z-gaussian_filter(z,sigma/dx)
    mask=shapely.contains_xy(area.geometry.union_all(),x[None,:],y[:,None]) if clip else np.ones_like(Z,bool)
    scale=np.percentile(abs(rel[mask]),97)
    print(dx,Z.min(),Z.max(),scale)
    gy,gx=np.gradient(z)
    f=1.7/np.percentile(np.hypot(gx,gy),94)
    light=(.76+.48*f*(gx+gy))/np.sqrt(1+f*f*(gx**2+gy**2))
    rgba=cmap(np.clip(.545+.65*rel/scale,0,1))
    rgba[:,:,:3]=np.clip(rgba[:,:,:3]*(.60+.66*light[:,:,None]),0,1)
    rgba[:,:,3]=mask
    bounds=[x[0]-dx/2,x[-1]+dx/2,y[-1]-dx/2,y[0]+dx/2]
    ax.imshow((rgba*255).astype('uint8'),extent=bounds,origin='upper')
    ax.set(xlim=bounds[:2],ylim=bounds[2:])
    ax.set_autoscale_on(False)
    ax.tick_params(labelsize=9)
    precision=2 if clip else 3
    ax.xaxis.set_major_formatter(lambda value,pos: f'{value/1e5:.{precision}f}')
    ax.yaxis.set_major_formatter(lambda value,pos: f'{value/1e6:.{precision}f}')
    if not clip:
        ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(1000))
    ax.set_xlabel('东坐标（×10⁵ m）',labelpad=2)
    ax.set_ylabel('北坐标（×10⁶ m）',labelpad=2)
fig=plt.figure(figsize=(16,6.6))
a=fig.add_axes([.04,.185,.497,.725])
bax=fig.add_axes([.555,.185,.405,.725])
render(a,A,2200,True)
render(bax,B,310)
bax.yaxis.tick_right()
bax.yaxis.set_label_position('right')
area.boundary.plot(ax=a,color='#42372b',linewidth=.52)
water=read('hydrography')
water.plot(ax=a,color='#174b86',linewidth=.22,alpha=.55)
river=water[water.gnis_name.fillna('').eq('Arikaree River')]
river.plot(ax=a,color='#0e2759',linewidth=1)
river.clip(detail).plot(ax=bax,color='#143165',linewidth=1.35)
reach=read('thalweg')
reach.plot(ax=bax,color='black',linewidth=1.7)
tr=read('transects')
tr.plot(ax=bax,color='#fa4014',linewidth=1.8)
for ax in [a,bax]:
    ax.scatter(mx,my,s=80 if ax is a else 108,c='#ff4825',edgecolors='black',lw=.8,marker='*',zorder=12)
a.set_title('ARIK 测站集水区地形与水系',pad=6,fontsize=13)
bax.set_title('测站附近河谷与实测河段',pad=6,fontsize=13)
bax.annotate('ARIK 流量测站',(mx,my),xytext=(26,-34),textcoords='offset points',bbox=dict(facecolor='white',alpha=.9,edgecolor='none',pad=2),arrowprops=dict(arrowstyle='-',color='black',lw=.9),zorder=15)
L,D,R,U=detail
a.add_patch(Rectangle((L,D),R-L,U-D,fill=False,edgecolor='black',ls='--',lw=1.3,zorder=15))
for y0,y1 in [(D,0),(U,1)]:
    fig.add_artist(ConnectionPatch(xyA=(R,y0),coordsA=a.transData,xyB=(0,y1),coordsB=bax.transAxes,color='#484848',lw=.7,zorder=16))
items=[Line2D([],[],color='#fa4014',label='实测横断面'),Line2D([],[],color='#143165',label='河流水系'),Line2D([],[],color='black',label='实测河段深泓线'),Line2D([],[],marker='*',color='none',markerfacecolor='#ff4825',markeredgecolor='black',markersize=12,label='ARIK 流量测站'),Rectangle((0,0),1,1,fill=False,ls='--',label='放大范围')]
legend_y=.111
fig.legend(handles=items,loc='center',bbox_to_anchor=(.329,legend_y),ncol=5,frameon=False,columnspacing=1.18)
bar=fig.add_axes([.738,legend_y-.0125,.17,.025])
bar.imshow(np.linspace(0,1,256)[None,:],cmap=cmap,aspect='auto')
bar.set_axis_off()
bar.text(-.04,.5,'谷地',transform=bar.transAxes,ha='right',va='center')
bar.text(1.04,.5,'山脊',transform=bar.transAxes,va='center')
bar.text(-.23,.5,'相对高差',transform=bar.transAxes,ha='right',va='center')
name=out/'ARIK流域地形与河谷局部放大图'
for ext,dpi in [('_预览.png',130),('.png',400),('.pdf',400)]:
    target = out.parents[1]/'论文'/'figures' if ext == '.pdf' else out
    target.mkdir(parents=True, exist_ok=True)
    fig.savefig(target/(name.name+ext),dpi=dpi,bbox_inches='tight',pad_inches=.075)

