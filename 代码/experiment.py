"""Reproduce the report from the three input tables. Run with Python 3.11, numpy>=2,
scipy, pandas, shapely>=2.1 and contourpy. No output files required."""
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
os.environ['MKL_NUM_THREADS'] = '1'
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree, ConvexHull
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from scipy.linalg import solve
from scipy.special import ndtr,ndtri
import contourpy, shapely as sh
import sys

np.set_printoptions(precision=6,suppress=True,linewidth=180)
base=Path(__file__).resolve().parents[1]/'数据集'
C,L,A=[pd.read_csv(base/(n+'.csv')) for n in ('collar','litho','assay')]
assert C.BHID.is_unique and set(C.BHID)==set(L.BHID)==set(A.BHID)
L=L[L.LITH.isin(['LIM','SAP'])]
ls=L.groupby('BHID').agg(a=('FROM','min'),b=('TO','max')).loc[C.BHID]
xy=C[['XCOLLAR','YCOLLAR']].to_numpy()
xy-=xy.min(0)
Z=C.ZCOLLAR.to_numpy()
top=Z-ls.a.to_numpy()
thick=(ls.b-ls.a).to_numpy()
full=ls.b.to_numpy()<C.TD.to_numpy()-1e-7
pairs=A.merge(L,on='BHID',suffixes=('','_L'))
A=pairs[(pairs.FROM>=pairs.FROM_L)&(pairs.TO<=pairs.TO_L)].copy()
hole=pd.Index(C.BHID).get_indexer(A.BHID)
d=(A.FROM.to_numpy()+A.TO.to_numpy())/2
xyz=np.c_[xy[hole],Z[hole]-d]
grade=A.NI_PCT.to_numpy()/100
rho=A.SG.to_numpy()
layer=A.LITH.to_numpy()
good=np.isfinite(grade)
poly=sh.Polygon(xy[ConvexHull(xy).vertices])
assert len(np.unique(xyz,axis=0))==len(d)
print('data',len(C),full.sum(),len(d),good.sum(),len(rho),poly.area)
rng=np.random.default_rng(20261221)
order=rng.permutation(len(C))
fold=np.empty(len(C),int)
fold[order]=np.arange(len(C))%5
rank=rng.random(len(C))
# Global 2D centered RBF, local 3D centered RBF. Each row is a linear prediction operator.
def kernel(x,y):
    return np.exp(-cdist(x,y,'sqeuclidean'))
def weights(x,q,scale,idw=False):
    u,v=x/scale,q/scale
    if x.shape[1]==2:
        if idw:
            w=1/np.maximum(cdist(v,u,'sqeuclidean'),1e-24)
            return w/w.sum(1,keepdims=True)
        k=kernel(u,u)
        inv=solve(k,np.eye(len(x)),assume_a='pos')
        w=kernel(v,u)@inv
        return w+(1-w.sum(1,keepdims=True))/len(u)
    k=12
    tree=cKDTree(u)
    data=[];cols=[]
    for start in range(0,len(v),4096):
        dist,idx=tree.query(v[start:start+4096],k=k)
        if idw:
            w=1/np.maximum(dist,1e-12)**2
            w/=w.sum(1,keepdims=True)
        else:
            a=u[idx]
            delta=a[:,:,None,:]-a[:,None,:,:]
            K=np.exp(-np.einsum('ijkl,ijkl->ijk',delta,delta))
            w=np.linalg.solve(K,np.exp(-dist**2)[:,:,None])[:,:,0]
            w+=(1-w.sum(1,keepdims=True))/k
        data.append(w);cols.append(idx)
    return csr_matrix((np.concatenate(data).ravel(),np.concatenate(cols).ravel(),np.arange(len(q)+1)*k),shape=(len(q),len(u)))
X=[xy,xy[full],xyz[good],xyz]
Y=[top,thick[full],grade[good],rho]
ids=[np.arange(len(C)),np.flatnonzero(full),hole[good],hole]
options=[[60,90,120,150],[40,65,90,120]]+[[[40,40,1.5],[40,40,2.5],[80,80,1.5],[80,80,2.5]]]*2
def cv(j,rate):
    x,y,h=X[j],Y[j],ids[j]
    pred=np.zeros_like(y);alt=pred.copy()
    errors=[];spacing=[]
    for k in range(5):
        test=fold[h]==k
        train=(fold[h]!=k)&(rank[h]<rate)
        holes=xy[np.unique(h[train])]
        spacing.append(cKDTree(holes).query(holes,k=2)[0][:,1].mean())
        inner=train&(fold[h]==(k+1)%5)
        core=train&~inner
        es=[]
        for s in options[j]:
            r=weights(x[core],x[inner],s)@y[core]-y[inner]
            es.append(np.mean(r*r))
        errors.append(es)
        s=options[j][np.argmin(es)]
        pred[test]=weights(x[train],x[test],s)@y[train]
        alt[test]=weights(x[train],x[test],s,True)@y[train]
    rmse=lambda v: np.sqrt(np.mean((v-y)**2))
    best=options[j][np.argmin(np.mean(errors,axis=0))]
    print('CV',j,rate,np.mean(spacing),best,rmse(pred),np.std(pred-y,ddof=1),rmse(alt))
    return best,np.std(pred-y,ddof=1)
if 'cv' in sys.argv:
    for r in [1,.75,.5]:
        for j in range(4): cv(j,r)
