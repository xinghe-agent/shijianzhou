"""从项目根目录运行 python 代码/river_main.py，固定种子重建所有表格和图。"""
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.interpolate import make_smoothing_spline
from river_flow import (DATA, OUT, save, sections, benchmark, field, flux, manual_q,
                        envelopes, profile, quad)
HAND, BOAT = 'ARIK_179','ARIK_131_T02'
N, BOOT, REPS = 400,500,100

def perturb(d,scale,rng):
    boat=len(d)==5
    x,h,u=(d[0],d[1],d[3] if boat else d[2])
    X,i,k=np.unique(x,return_index=True,return_inverse=True)
    H=h[i]
    B=d[-1] if boat else x[-1]
    sx,sh,sv,bh,bv=scale
    # 同一垂线共享横坐标及水深，岸端固定，内部坐标允许重排。
    Y=X.copy()
    active=(X>0)&(X<B)
    if sx:
        sel=active.copy()
        while sel.any():
            Y[sel]=X[sel]+rng.normal(0,sx,sel.sum())
            sel=active&((Y<=0)|(Y>=B))
    D=H.copy()
    positive=H>0
    if sh or bh:
        while True:
            bias=rng.normal(0,bh)
            if (H[positive]+bias>0).all(): break
        sel=positive.copy()
        while sel.any():
            D[sel]=H[sel]+bias+rng.normal(0,sh,sel.sum())
            sel=positive&(D<=0)
    V=u+rng.normal(0,sv,len(u))+rng.normal(0,bv)
    if boat:
        return flux(field((Y[k],D[k],d[2],V,B)),B)[0]
    j=Y.argsort()
    return manual_q((Y[j],D[j],V[j]),False,'辛普森',16)[0]

def uncertainty(hand,boat):
    rng=np.random.default_rng(20261222)
    cases={'坐标':[.005,0,0,0,0],'水深':[0,.005,0,0,0],'流速':[0,0,.01,0,0],
           '联合减半':[.0025,.0025,.005,0,0],'联合':[.005,.005,.01,0,0],
           '联合加倍':[.01,.01,.02,0,0],'共享水深偏差':[.005,.005,.01,.005,0],
           '共享流速偏差':[.005,.005,.01,0,.01]}
    rows=[]; samples={}
    for key,d in [(HAND,hand),(BOAT,boat)]:
        base=perturb(d,[0]*5,rng)
        for label,scale in cases.items():
            q=np.array([perturb(d,scale,rng) for _ in range(N)])
            samples[key+'_'+label]=q
            std=q.std(ddof=1)
            low,high=np.quantile(q,[.025,.975])
            m=q.mean()
            rows.append(dict(id=key,case=label,N=N,base=base,mean_Q=m,std=std,lower=low,upper=high,
                    mean_low=m-1.96*std/np.sqrt(N),mean_high=m+1.96*std/np.sqrt(N),
                    **dict(zip(['sx','sh','sv','shared_h','shared_v'],scale))))
    save('mc_draws',samples)
    save('uncertainty',rows)

def designs(d):
    rng=np.random.default_rng(91)
    rows=[]
    for real in [False,True]:
        if real:
            xx,hh,_,_=envelopes(d)
            pool=xx[np.unique(d[0],return_counts=True)[1]>=4]
            B=d[-1]
            full=field(d)
            ref=flux(full,B)[0]
            left,right=pool[[0,-1]]
        else:
            B=1
            left,right=.02,.98
            ref=1/3
        X=np.linspace(left,right,1001)
        H=np.interp(X,xx,hh) if real else 4*X*(1-X)
        A=np.linspace(0,1,33)
        check=np.linspace(0,B,161)
        Vref=full(check,A)[1] if real else np.broadcast_to(1-A[:,None],(33,161))
        for M in [24,48,96]:
            n=M//4
            for name in ['等间距','深水加密','近岸加密','分层随机','自适应']:
                errors=[]; rms=[]
                for _ in range(REPS if name=='分层随机' else 1):
                    chosen=[]; blocks=[]; rates=[]
                    def add(z):
                        if real:
                            x=pool[np.argmin(np.where(np.isin(pool,chosen),np.inf,abs(pool-z)))]
                            ids=list(np.flatnonzero(d[0]==x))
                            indices=[]
                            for target in [.15,.4,.65,.9]:
                                indices.append(ids.pop(np.argmin(abs(d[2][ids]-target))))
                            h=d[1][indices[0]]
                            a,u=d[2][indices],d[3][indices]
                        else:
                            x=z; h=4*x*(1-x)
                            a=np.array([.15,.4,.65,.9]); u=1-a
                        chosen.append(x)
                        blocks.append(np.array([np.full(4,x),np.full(4,h),a,u]))
                        rates.append(h*u.mean())
                    t=np.linspace(0,1,n)
                    if name=='自适应':
                        t=np.linspace(0,1,max(4,n//2))
                    if name=='近岸加密': t=(1-np.cos(np.pi*t))/2
                    if name=='分层随机': t[1:-1]=(np.arange(n-2)+rng.random(n-2))/(n-2)
                    if name=='深水加密':
                        c=np.cumsum(H); t=(np.interp(t,c/c[-1],X)-left)/(right-left)
                    for z in left+t*(right-left): add(z)
                    while len(chosen)<n:
                        j=np.argsort(chosen)
                        xs=np.array(chosen)[j]
                        score=np.diff(xs)*(abs(np.diff(np.array(rates)[j]))+1e-8)
                        if real:
                            score[~np.array([np.any((pool>l)&(pool<r)) for l,r in zip(xs[:-1],xs[1:])])]=-1
                        k=score.argmax()
                        add((xs[k]+xs[k+1])/2)
                    assert len(set(chosen))*4==M
                    f=field((*np.hstack(blocks),B))
                    errors.append(abs(flux(f,B)[0]/ref-1)*100)
                    h,v,_=f(check,A)
                    rms.append(np.sqrt(np.average(np.mean((v-Vref)**2,axis=0),weights=h)))
                rows.append(dict(case=BOAT if real else '解析断面',scheme=name,M=M,repeats=len(errors),
                    reference=ref,mean_pct=np.mean(errors),std_pct=np.std(errors,ddof=int(len(errors)>1)),
                    p95_pct=np.quantile(errors,.95),velocity_rmse=np.mean(rms)))
    save('design',rows)

def fit(x,y,kind,param):
    if kind in ('线性','多项式'):
        return np.poly1d(np.polyfit(x,y,int(param)))
    if kind=='幂函数':
        # 给定偏移量和指数时，幅度可直接最小二乘消元。
        def calc(h,b):
            w=(x-h)**b
            alpha=max(1e-12,w@y/(w@w))
            return np.sum((y-alpha*w)**2),alpha
        def inner(h):
            return minimize_scalar(lambda b:calc(h,b)[0],bounds=(.05,6),method='bounded')
        h=minimize_scalar(lambda h:inner(h).fun,bounds=(-1,min(0,x.min()-.001)),method='bounded').x
        b=inner(h).x
        a=calc(h,b)[1]
        def power(z): return a*np.maximum(z-h,0)**b
        power.parameters=(a,h,b)
        return power
    z,k,w=np.unique(x,return_inverse=True,return_counts=True)
    return make_smoothing_spline(z,np.bincount(k,weights=y)/w,w=w.astype(float),lam=param)

def rating(s):
    s=s.sort_values('datetime_utc').copy()
    s['reason']=np.select([s.sampling_issue.eq('location dry'),s.has_stage_discharge.ne(1),
        s.discharge_m3s.lt(0),s.gauge_id.ne('ARIK.AOS.gauge')|s.measurement_location.ne('ARIK.AOS.discharge'),
        s.qrev_uncertainty95_pct.notna(),s.stage_status.isna()],
        ['干涸','缺测','负流量','测站标识异常','ADCP质量提示，保留','水位状态未记，保留'],default='保留')
    ok=s.reason.str.contains('保留')
    s['split']=np.where(~ok,'排除',np.where(s.datetime_utc.str[:4]<'2023','训练','验证'))
    save('rating_audit',s.reset_index())
    t=s[ok]
    n=(t.split=='训练').sum()
    x,y=t.stage_m.to_numpy()[:n],t.discharge_m3s.to_numpy()[:n]
    test=t.iloc[n:]
    z=test.stage_m.to_numpy()
    grid=np.linspace(x.min(),x.max(),201)
    ext=np.linspace(x.max(),x.max()+.2,51)
    rng=np.random.default_rng(157)
    L=8
    ix=(rng.integers(0,n-L+1,((BOOT),(n+L-1)//L,1))+np.arange(L)).reshape(BOOT,-1)[:,:n]
    rows=[]; forecasts=[]; curves=[]; tune=[]
    for name,params in {'线性':[1],'幂函数':[0],'多项式':[2,3],'平滑样条':[.00001,.0001,.001,.01,.1,1]}.items():
        def score(p):
            errors=[]
            for ids in np.array_split(np.arange(n//2,n),4):
                f=fit(x[:ids[0]],y[:ids[0]],name,p)
                errors.extend(f(x[ids])-y[ids])
            rmse=np.sqrt(np.mean(np.square(errors)))
            tune.append(dict(model=name,param=p,rolling_rmse=rmse))
            return rmse
        param=min(params,key=score)
        f=fit(x,y,name,param)
        if name=='幂函数':
            save('power_parameters',[dict(zip(['alpha','H0','beta'],f.parameters))])
        pred=f(z)
        res=y-f(x)
        zz=np.r_[z,grid]
        neighbors=np.argsort(abs(zz[:,None]-x),axis=1)[:,:25]
        samples=np.array([fit(x[j],y[j],name,param)(zz) for j in ix])
        samples+=res[neighbors[np.arange(len(zz)),rng.integers(0,25,samples.shape)]]
        lo,hi=np.quantile(samples,[.025,.975],axis=0)
        err=test.discharge_m3s.values-pred
        cover=(test.discharge_m3s.values>=lo[:len(z)])&(test.discharge_m3s.values<=hi[:len(z)])
        rows.append(dict(model=name,parameter=param,train=n,test=len(z),RMSE=np.sqrt(np.mean(err**2)),
            MAE=np.mean(abs(err)),bias=err.mean(),coverage=cover.mean(),Hmin=x.min(),Hmax=x.max(),
            residual_H_corr=np.corrcoef(err,z)[0,1],residual_time_corr=np.corrcoef(err,np.arange(len(z)))[0,1],
            negative_in_range=(f(grid)<0).any(),decreasing_in_range=(np.diff(f(grid))<0).any(),
            extrap_min=f(ext).min(),extrap_max=f(ext).max(),extrap_decreasing=(np.diff(f(ext))<0).any()))
        forecasts.append(pd.DataFrame(dict(model=name,id=test.index,date=test.datetime_utc.values,H=z,
            Q=test.discharge_m3s.values,pred=pred,residual=err,lower=lo[:len(z)],upper=hi[:len(z)],
            covered=cover,outside=(z<x.min())|(z>x.max()))))
        curves.append(pd.DataFrame(dict(model=name,H=np.r_[grid,ext],pred=f(np.r_[grid,ext]),
            lower=np.r_[lo[len(z):],np.full(len(ext),np.nan)],upper=np.r_[hi[len(z):],np.full(len(ext),np.nan)])))
    save('rolling',tune)
    save('predictions',pd.concat(forecasts))
    save('curves',pd.concat(curves))
    print(save('rating',rows)[['model','RMSE','MAE','coverage']])

def checks():
    def read(k): return pd.read_csv(OUT/(k+'.csv'))
    boat=read('adcp')
    assert np.allclose(boat.Q,boat.observed+boat.blind)
    assert np.isfinite(boat.Q).all() and np.isfinite(read('manual').Q).all()
    samples=read('mc_draws')
    for t in read('uncertainty').itertuples():
        q=samples[t.id+'_'+t.case]
        assert np.allclose([q.mean(),q.std(),*q.quantile([.025,.975])],[t.mean_Q,t.std,t.lower,t.upper])
    for name,g in read('predictions').groupby('model'):
        r=read('rating').set_index('model').loc[name]
        assert np.allclose([np.sqrt(np.mean((g.Q-g.pred)**2)),g.covered.mean()],[r.RMSE,r.coverage])
    assert (read('design').groupby(['case','M']).size()==5).all()
    print('流量分解、模拟区间、预测指标与布点预算核对通过')

if __name__=='__main__':
    s,p,a=[pd.read_csv(DATA/(k+'.csv')) for k in ['surveys','cross_section_points','adcp_cells']]
    s=s.set_index('survey_id')
    assert s.index.is_unique
    assert p.survey_id.isin(s.index).all() and a.survey_id.isin(s.index).all()
    benchmark()
    hand,tracks=sections(s,p,a)
    print('有效人工断面、航次',len(hand),len(tracks),flush=True)
    designs(tracks[BOAT])
    rating(s)
    uncertainty(hand[HAND],tracks[BOAT])
    checks()
    from river_plot import draw
    draw(HAND,BOAT,hand[HAND],tracks[BOAT])
    print('计算和绘图完成',OUT)
