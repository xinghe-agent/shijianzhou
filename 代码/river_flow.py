"""ARIK 断面重构与积分。运行 python 代码/river_main.py 完成全部实验。"""
from pathlib import Path
from time import perf_counter
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.interpolate import CubicSpline, RectBivariateSpline
from matplotlib.tri import Triangulation, LinearTriInterpolator

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'数据集/data2'
OUT = ROOT/'temp/river'
FIG = ROOT/'绘图/问题二/流量分析图'
for path in [OUT, FIG]:
    path.mkdir(parents=True, exist_ok=True)

def save(name, rows):
    df = pd.DataFrame(rows)
    df.to_csv(OUT/(name+'.csv'), index=False, encoding='utf-8-sig')
    return df

METHODS = ['梯形','辛普森','高斯','样条']

@lru_cache(None)
def quad(n, method):
    """单位区间求积节点与权重，样条权重来自单位基向量的样条解析积分。"""
    assert n%2 == 0
    x = np.linspace(0,1,n+1)
    if method == '高斯':
        t,w = np.polynomial.legendre.leggauss(3)
        return ((np.arange(n)[:,None]+(1+t)/2)/n).ravel(), np.tile(w,n)/(2*n)
    if method == '样条':
        return x,CubicSpline(x,np.eye(n+1)).integrate(0,1)
    w = np.ones(n+1)
    w[1:-1] = 2
    if method == '辛普森':
        w[1::2] = 4
    return x,w/w.sum()

def manual(t):
    t = t.sort_values('distance_m')
    x,h,u = t[['distance_m','depth_m','mean_velocity_mps']].values.T
    return x-x[0],h,u

def profile(d, spline=False):
    x,h,u = d
    if not spline:
        return lambda z: (np.interp(z,x,h),np.interp(z,x,u)),False
    H,V = [CubicSpline(x,a,bc_type='natural') for a in [h,u]]
    neg = np.min(H(H.derivative().roots(extrapolate=False)),initial=0)<-1e-10
    return lambda z: (np.interp(z,x,h) if neg else np.maximum(H(z),0),V(z)),neg

def manual_q(d,spline,method,n):
    f,neg = profile(d,spline)
    t,w = quad(n,method)
    x = d[0]
    dx = np.diff(x)
    h,u = f(x[:-1,None]+dx[:,None]*t)
    return dx@((h*u)@w),neg

def recover(t):
    t = t.sort_values(['ensemble','cell'])
    r = t.drop_duplicates('ensemble')
    dt = r.ensemble_duration_s.to_numpy().copy()
    if r.ensemble.iloc[0]==1 and np.isnan(dt[0]):
        dt[0]=0  # 第一帧为相对轨迹原点
    good = t[(t.passes_all_qrev_filters==1)&(t.above_sidelobe_limit==1)&
             (t.selected_transect==1)&(t.coordinate_system=='Earth')].dropna(
             subset=['east_velocity_mps','north_velocity_mps','water_depth_m','cell_depth_m'])
    info = dict(raw=len(t),valid=len(good),reason='通过')
    if r.ensemble.iloc[0]!=1 or np.any(np.diff(r.ensemble)!=1) or not np.isfinite(dt).all():
        return None,dict(info,reason='航迹时段缺失')
    pos = np.cumsum(r[['boat_east_velocity_mps','boat_north_velocity_mps']].values*dt[:,None],axis=0)
    _,s,v = np.linalg.svd(pos-pos.mean(0),full_matrices=False)
    info['axis_ratio']=s[1]/s[0]
    if s[1]/s[0]>.15:
        return None,dict(info,reason='航迹偏离直线')
    e = v[0]
    if ((pos[-1]-pos[0])@e>0) != (r.start_bank.iloc[0]=='Left'):
        e=-e
    normal = np.array([-e[1],e[0]])
    u = good[['east_velocity_mps','north_velocity_mps']].values@normal
    if u.mean()<0:
        normal=-normal
        u=-u
    x = pos@e
    x = x-x.min()+r.left_bank_gap_m.iloc[0]
    B = x.max()+r.right_bank_gap_m.iloc[0]
    idx = good.ensemble.to_numpy()-1
    h = good.water_depth_m.to_numpy()
    info.update(width=B,normal_E=normal[0],normal_N=normal[1])
    return (x[idx],h,good.cell_depth_m.to_numpy()/h,u,B),info

def envelopes(d):
    x,h,a,u,B=d
    xx,i,k=np.unique(x,return_index=True,return_inverse=True)
    lo,hi=np.ones(len(i)),np.zeros(len(i))
    np.minimum.at(lo,k,a)
    np.maximum.at(hi,k,a)
    return xx,h[i],lo,hi

def field(d, smooth=False):
    """在物理坐标三角剖分，限制在各垂线有效上下界之间，岸外延拓端部剖面。"""
    x,h,a,u,B=d
    xx,hh,lo,hi=envelopes(d)
    tri=LinearTriInterpolator(Triangulation(x,h*a),u)
    if smooth:
        # 在规则相对深度网格重采样观测带，再以二元平滑样条拟合。
        X=np.linspace(xx[0],xx[-1],90)
        Z=np.linspace(0,1,31)
        A=np.clip(Z[:,None],np.interp(X,xx,lo),np.interp(X,xx,hi))
        U=tri(np.broadcast_to(X,A.shape),A*np.interp(X,xx,hh)).filled(np.nan)
        for row in U:
            valid=np.isfinite(row)
            row[~valid]=np.interp(X[~valid],X[valid],row[valid])
        sp=RectBivariateSpline(Z,X,U,s=U.size*.01**2)
    def sample(X,A,flat=False):
        Y=np.clip(X,xx[0],xx[-1])
        H=np.interp(X,np.r_[0,xx,B],np.r_[0,hh,0])
        L,R=np.interp(Y,xx,lo),np.interp(Y,xx,hi)
        depth=np.interp(Y,xx,hh)
        P=np.clip(A[:,None],L,R)
        Y2=np.broadcast_to(Y,P.shape)
        raw=tri(Y2,P*depth).filled(np.nan)
        mask=(A[:,None]>=L)&(A[:,None]<=R)&(X==Y)&np.isfinite(raw)
        V=sp.ev(P,Y2) if smooth else raw
        bad=~np.isfinite(V)
        if bad.any():
            # 弯曲河床使映射点偶尔落在三角网外，沿最近垂线补偿。
            for j in np.flatnonzero(bad.any(0)):
                ids=np.flatnonzero(x==xx[np.argmin(abs(xx-Y[j]))])
                ids=ids[np.argsort(a[ids])]
                V[bad[:,j],j]=np.interp(P[bad[:,j],j],a[ids],u[ids])
        if not flat:
            V=V*np.minimum(1,(1-A[:,None])/np.maximum(1-R,1e-12))
        return H,V,mask
    return sample

def flux(f,B,method='辛普森',n=160,m=32,flat=False):
    x,w=quad(n,method)
    a,b=quad(m,method)
    h,v,mask=f(B*x,a,flat)
    q=b[:,None]*v*(B*w*h)
    return q.sum(),q[mask].sum()

def benchmark():
    rows=[]
    for kind in ['多项式','指数','离散重构']:
        for method in METHODS:
            prev=np.nan
            for n in [2,4,8,16,32,64]:
                x,w=quad(n,method)
                t=perf_counter()
                true=1/3 if kind=='多项式' else 2*(3-np.e)
                h=4*x*(1-x)
                if kind=='离散重构':
                    z=np.linspace(0,1,n+1)
                    val=manual_q((z,4*z*(1-z),np.exp(z)/2),False,method,4)[0]
                else:
                    val=w@(1-x)*((h*(1 if kind=='多项式' else np.exp(x)))@w)
                err=abs(val-true)
                order=np.log2(prev/err) if min(err,prev)>1e-13 and np.isfinite(prev) else np.nan
                rows.append(dict(case=kind,method=method,n=n,Q=val,exact=true,error=err,
                                 relative=err/true,order=order,seconds=perf_counter()-t))
                prev=err
                if kind=='多项式' and method!='梯形':
                    assert err<1e-12
    return save('benchmark',rows)

def sections(s,p,a):
    audit,rows,boats,hand,tracks=[],[],[],{},{}
    for key,t in p.groupby('survey_id'):
        d=manual(t)
        x,h,u=d
        ok=h[0]==h[-1]==0 and np.all(np.diff(x)>0) and t.basic_valid.all()
        audit.append(dict(id=key,raw=len(t),valid=t.basic_valid.sum(),reason='通过' if ok else '岸端或测点不完整'))
        if not ok: continue
        hand[key]=d
        for spl in [False,True]:
            for method in METHODS:
                for n in [2,4,8,16]:
                    start=perf_counter()
                    q,neg=manual_q(d,spl,method,n)
                    rows.append(dict(id=key,model='自然样条' if spl else '线性',method=method,n=n,
                        Q=q,official=s.at[key,'discharge_m3s'],fallback=neg,seconds=perf_counter()-start))
    for key,t in a.groupby('transect_id'):
        sid=t.survey_id.iloc[0]
        d,info=recover(t)
        audit.append(dict(id=key,**info))
        if d is None: continue
        tracks[key]=d
        for model in ['三角线性','平滑样条','近底恒速']:
            f=field(d,model=='平滑样条')
            for method in METHODS:
                for n in ([40,80,160,320] if model=='三角线性' else [160]):
                    start=perf_counter()
                    q,obs=flux(f,d[-1],method,n,n//5,model=='近底恒速')
                    boats.append(dict(id=key,survey=sid,model=model,method=method,n=n,m=n//5,Q=q,
                        observed=obs,blind=q-obs,official=s.at[sid,'discharge_m3s'],
                        qrev_pct=s.at[sid,'qrev_uncertainty95_pct'],seconds=perf_counter()-start))
    save('section_audit',audit)
    for name,data in [('manual',rows),('adcp',boats)]:
        df=pd.DataFrame(data)
        df['difference']=df.Q-df.official
        df['abs_error']=abs(df.difference)
        save(name,df)
    return hand,tracks
