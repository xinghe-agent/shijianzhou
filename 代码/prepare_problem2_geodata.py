"""Rebuild map layers from downloaded official inputs and the project's 数据.zip.
First run plot_problem2_location.py only if the delivered GeoPackage exists.
This preparation script downloads official map layers, caching them in temp/river_map_sources.
"""
from pathlib import Path
import json, zipfile
import requests
import geopandas as gpd
import numpy as np
from scipy.io import loadmat
from shapely.geometry import Point, LineString
ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/"temp/river_map_sources"; CACHE.mkdir(parents=True,exist_ok=True)
OUT=ROOT/"绘图/问题二/地理数据"; OUT.mkdir(parents=True,exist_ok=True)
GP=OUT/"ARIK_map_layers.gpkg"
BASE="https://services1.arcgis.com/CMacGMvXwrlrpmOR/arcgis/rest/services/NEON_D10_ARIK_GEOMORPH_20171025_L4_VB/FeatureServer"

def download(url,path,params=None):
    if path.exists():return
    r=requests.get(url,params=params,timeout=90);r.raise_for_status();path.write_bytes(r.content)

for i in range(5):
    download(f"{BASE}/{i}/query",CACHE/f"morph_{i}.geojson",{'f':'geojson','where':'1=1','outFields':'*','outSR':4326})
download('https://data.neonscience.org/api/v0/locations/ARIK.AOS.discharge',CACHE/'location.json')
download('https://www.neonscience.org/sites/default/files/NEONAquaticWatershed_1.zip',CACHE/'watersheds.zip')
with zipfile.ZipFile(CACHE/'watersheds.zip') as z:z.extractall(CACHE/'watersheds')
if not (CACHE/'nhd_flowlines.geojson').exists():
    url='https://hydro.nationalmap.gov/arcgis/rest/services/nhd/MapServer/6/query'
    params={'f':'geojson','where':'ftype=460','geometry':'-103.90,39.15,-102.34,39.91','geometryType':'esriGeometryEnvelope','inSR':4326,'spatialRel':'esriSpatialRelIntersects','outFields':'gnis_name,ftype,permanent_identifier','outSR':4326,'resultRecordCount':2000}
    features=[];offset=0
    while True:
        params['resultOffset']=offset
        r=requests.get(url,params=params,timeout=90);r.raise_for_status();d=r.json()
        if 'error' in d:raise RuntimeError(d['error'])
        fs=d.get('features',[]);features.extend(fs)
        if not d.get('properties',{}).get('exceededTransferLimit',False) and len(fs)<2000:break
        if not fs:raise RuntimeError('Unexpected empty truncated response')
        offset+=len(fs)
    (CACHE/'nhd_flowlines.geojson').write_text(json.dumps({'type':'FeatureCollection','features':features}),encoding='utf8')
raw=CACHE/'raw';raw.mkdir(exist_ok=True)
with zipfile.ZipFile(ROOT/'数据.zip') as z:
    for name in z.namelist():
        if '/ADCP_raw/' in name and name.endswith('.mat'):
            (raw/Path(name).name).write_bytes(z.read(name))

def save(df,name):df.to_file(GP,layer=name,driver='GPKG')
w=gpd.read_file(next((CACHE/'watersheds').rglob('*Watershed.shp'))).to_crs(4326)
w=w[w.SiteID.eq('ARIK')][['SiteID','geometry']]
w.geometry=w.geometry.make_valid()
save(w,'watershed')
h=gpd.read_file(CACHE/'nhd_flowlines.geojson');h=gpd.clip(h,w);save(h[~h.geometry.is_empty],'hydrography')
for i,name in [(0,'sensors'),(1,'survey_points'),(2,'thalweg'),(3,'geomorphic_features'),(4,'channel_habitats')]:save(gpd.read_file(CACHE/f'morph_{i}.geojson'),name)
t=gpd.read_file(CACHE/'morph_1.geojson').to_crs(32613);lines=[]
for key,g in t.groupby('mapCode'):
    xy=np.array([[p.x,p.y] for p in g.geometry]);_,_,vh=np.linalg.svd(xy-xy.mean(0),full_matrices=False)
    order=np.argsort((xy-xy.mean(0))@vh[0])
    lines.append({'name':key.replace('Transect_',''),'geometry':LineString(xy[order])})
save(gpd.GeoDataFrame(lines,crs=32613).to_crs(4326),'transects')
points=[]
for path in sorted(raw.glob('*.mat')):
    m=loadmat(path,simplify_cells=True)['meas_struct']
    for t in m['transects']:
        gps=t['gps']
        if not isinstance(gps,dict):continue
        x=np.asarray(gps['ggaLonEns_deg']);y=np.asarray(gps['ggaLatEns_deg']);q=np.asarray(gps['diffQualEns'])
        for k in np.atleast_1d(t['inTransectIdx']).astype(int)-1:
            if np.isfinite(x[k]) and np.isfinite(y[k]) and -103<x[k]<-102 and 39<y[k]<40 and np.isfinite(q[k]) and q[k]>0:
                points.append({'date':str(t['dateTime']['date']),'transect':t['fileName'],'ensemble':int(k+1),'fix_quality':float(q[k]),'geometry':Point(x[k],y[k])})
gps=gpd.GeoDataFrame(points,crs=4326);save(gps,'gps_points');lines=[]
for (date,name),g in gps.groupby(['date','transect']):
    g=g.sort_values('ensemble')
    for _,segment in g.groupby((g.ensemble.diff().fillna(1)>1).cumsum()):
        if len(segment)>1:lines.append({'date':date,'transect':name,'geometry':LineString(segment.geometry.tolist())})
save(gpd.GeoDataFrame(lines,crs=4326),'gps_tracks')
d=json.loads((CACHE/'location.json').read_text(encoding='utf8'))['data']
save(gpd.GeoDataFrame([{'name':'ARIK discharge','geometry':Point(d['locationDecimalLongitude'],d['locationDecimalLatitude'])}],crs=4326),'station')
print(GP)
