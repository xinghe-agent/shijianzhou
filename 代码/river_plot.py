"""论文插图同时保存为 320 dpi PNG 和嵌入字体的 PDF。"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter
import numpy as np
import pandas as pd
from river_flow import OUT,FIG,field,profile,envelopes

ink='#16344c'
blue='#2066ac'
teal='#008879'
rust='#ca5226'
gold='#dc9516'
colors=[blue,teal,rust,'#795897',gold]
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10,
    'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9caebb',
    'axes.labelcolor':ink,'text.color':ink,'axes.titlelocation':'left','axes.titlepad':10,
    'axes.titleweight':'bold','axes.titlesize':11,'axes.grid':True,'grid.color':'#dfe8eb',
    'axes.axisbelow':True,'xtick.color':ink,'ytick.color':ink,'legend.frameon':False,
    'legend.fontsize':9,'lines.linewidth':1.8,'pdf.fonttype':42,'axes.unicode_minus':False})
def read(k):
    return pd.read_csv(OUT/(k+'.csv'))

def finish(fig,name):
    for ext in ['png','pdf']:
        fig.savefig(FIG/(name+'.'+ext),dpi=320,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)

def pair(tall=False):
    return plt.subplots(*( (2,1) if tall else (1,2)),figsize=(9,5.6 if tall else 3.8),layout='constrained')

def draw(hand,boat,d,b):
    x,h,u=d
    X=np.linspace(0,x[-1],501)
    fig,axes=pair(True)
    for j,(ax,label) in enumerate(zip(axes,['水深（m）','垂线平均流速（m/s）'])):
        y=profile(d)[0](X)[j]
        if j==0:
            ax.fill_between(X,0,y,color='#d4eaf5')
            ax.invert_yaxis()
        ax.plot(X,y,color=blue,label='分段线性')
        f,neg=profile(d,True)
        if not neg or j:
            ax.plot(X,f(X)[j],'--',color=rust,label='自然样条')
        ax.scatter(x,[h,u][j],s=21,c=ink,zorder=4,edgecolors='white',linewidths=.5,label='实测点')
        ax.set(xlim=(0,x[-1]),ylabel=label)
        ax.legend(ncol=3,loc='upper right',bbox_to_anchor=(1,1.22))
    axes[0].set_title('（a）断面地形   /   '+hand)
    axes[1].set_title('（b）垂线平均流速')
    axes[1].set_xlabel('沿测量带距离（m）')
    finish(fig,'01_人工断面与流速')

    fig,axes=pair(True)
    xx,hh,lo,hi=envelopes(b)
    cmap=LinearSegmentedColormap.from_list('water',['#a33625','#f1ab7b','#f7f4e9','#67bcb8','#005772'])
    for j,ax in enumerate(axes):
        X=np.linspace(*([(0,b[-1]),(xx[0],xx[-1])][j]),600)
        A=np.linspace(0,1,121)
        H,V,mask=field(b)(X,A)
        Z=A[:,None]*H
        if j: V=np.where(mask,V,np.nan)
        im=ax.pcolormesh(np.broadcast_to(X,V.shape),Z,V,cmap=cmap,vmin=-.45,vmax=.45,
                         shading='gouraud',rasterized=True)
        ax.plot(X,H,color=ink,lw=1.3)
        for a in (lo,hi): ax.plot(xx,hh*a,color=ink,lw=.65,alpha=.75)
        if j:
            ax.scatter(b[0],b[1]*b[2],s=1,c=ink,alpha=.55)
            ax.set_ylim(max(hh*hi)+.01,min(hh*lo)-.01)
        else:
            ax.set_ylim(max(hh)*1.06,0)
            for z in xx[[0,-1]]: ax.axvline(z,color=ink,ls='--',lw=1)
            for l,r in [(0,xx[0]),(xx[-1],b[-1])]:
                ax.text((l+r)/2,max(hh)*.83,'岸边延拓',ha='center',fontsize=9)
        ax.set(xlim=(X[0],X[-1]),ylabel='水面下深度（m）')
    axes[0].set_title('（a）全断面法向流速   /   '+boat+'     虚线为有效测速范围两端')
    axes[1].set_title('（b）有效观测带局部放大   /   黑点为通过筛选的水层单元')
    axes[1].set_xlabel('距左岸距离（m）')
    fig.colorbar(im,ax=axes,label='法向流速（m/s）',extend='both',shrink=.9)
    finish(fig,'02_ADCP二维流速场')

    ad=read('adcp').query("method=='辛普森' and n==160")
    t=ad.query("model=='三角线性'")
    fig,ax=plt.subplots(figsize=(10,4.2),layout='constrained')
    i=np.arange(len(t))
    ax.bar(i,t.observed*1000,color=teal,label='观测覆盖区')
    ax.bar(i,t.blind*1000,bottom=t.observed*1000,color='#a6c9e6',label='盲区补偿')
    ax.scatter(i,t.Q*1000,color=ink,s=22,zorder=4,label='重构总量')
    ax.scatter(i,ad.query("model=='近底恒速'").Q*1000,marker='x',color=rust,s=30,label='近底恒速')
    for k,(_,g) in enumerate(t.groupby('survey')):
        ids=np.flatnonzero(t.survey==g.survey.iloc[0])
        ax.hlines(g.official.iloc[0]*1000,ids.min()-.5,ids.max()+.5,color=gold,lw=2.2,
                  ls='--',label='测次报告值' if k==0 else None)
    ax.axhline(0,color=ink,lw=.9)
    ax.set_xticks(i,[v[5:].replace('_T',' / ') for v in t.id],rotation=40,ha='right')
    ax.set(ylabel='流量（L/s）',xlabel='测次编号 / 航次编号',xlim=(-.6,len(t)-.4))
    ax.legend(ncol=5,loc='lower center',bbox_to_anchor=(.5,1))
    finish(fig,'03_重复航次与盲区补偿')

    df=read('benchmark').query("case=='指数'")
    fig,(ax,bx)=pair()
    for j,(label,g) in enumerate(df.groupby('method',sort=False)):
        ax.loglog(g.n,g.error,'o-',ms=4,color=colors[j],label=label)
        bx.plot(g.n,g.order,'o-',ms=4,color=colors[j])
    for a in [ax,bx]:
        a.set_xscale('log',base=2)
        a.set_xticks([2,4,8,16,32,64])
        a.xaxis.set_major_formatter(ScalarFormatter())
        a.set_xlabel('每个方向的子区间数')
    ax.set(ylabel='绝对误差',title='（a）指数参考断面的积分误差')
    bx.set(ylabel='表观收敛阶',title='（b）相邻两级网格的收敛阶',ylim=(0,6.6))
    ax.legend(loc='lower left',ncol=2)
    finish(fig,'04_积分误差与收敛阶')

    mc=read('uncertainty')
    fig,axes=pair()
    for j,(ax,key) in enumerate(zip(axes,[hand,boat])):
        t=mc[mc.id==key]
        i=np.arange(len(t))
        for k,row in enumerate(t.itertuples()):
            c=rust if k==4 else blue if k<3 else teal
            ax.hlines(k,row.lower*1000,row.upper*1000,color=c,lw=2.4)
            ax.scatter(row.mean_Q*1000,k,color=c,s=38,edgecolor='white',zorder=3)
        ax.axvline(t.base.iloc[0]*1000,color=ink,ls='--',lw=1.2)
        ax.set_yticks(i,t.case)
        ax.set(xlabel='流量（L/s）',ylim=(7.6,-.6),title=['（a）人工断面   ','（b）ADCP 航次   '][j]+key)
    fig.supxlabel('圆点为模拟均值，横线为 95% 分位区间，虚线为未扰动流量',fontsize=9)
    finish(fig,'05_测量误差与流量区间')

    df=read('design')
    fig,axes=pair()
    for j,(ax,(case,t)) in enumerate(zip(axes,df.groupby('case',sort=False))):
        for k,(label,g) in enumerate(t.groupby('scheme',sort=False)):
            ax.plot([0,1,2],g.mean_pct,marker='os^Dv'[k],label=label,color=colors[k],ms=5)
        ax.set_xticks([0,1,2],[24,48,96])
        ax.set(xlabel='总测速点数',ylabel='流量绝对相对误差（%）',title=['（a）解析断面','（b）实测回溯   '+boat][j])
        ax.set_ylim(bottom=0)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='outside lower center',ncol=5)
    finish(fig,'06_五种布点方案')

    s=read('rating_audit')
    train=s[s.split=='训练']
    valid=s[s.split=='验证']
    cv=read('curves')
    fig,axs=plt.subplots(2,2,figsize=(9,6.6),sharex=True,sharey=True,layout='constrained')
    for ax,(name,g) in zip(axs.flat,cv.groupby('model',sort=False)):
        z=g.dropna()
        e=g[g.lower.isna()]
        ax.fill_between(z.H,1000*z.lower,1000*z.upper,color='#cee2f2',label='95% 预测区间')
        ax.scatter(train.stage_m,train.discharge_m3s*1000,s=10,alpha=.55,color='#476178',label='训练')
        ax.scatter(valid.stage_m,valid.discharge_m3s*1000,s=17,color=rust,marker='^',label='验证')
        ax.plot(z.H,z.pred*1000,color=blue,label='拟合')
        ax.plot(e.H,e.pred*1000,'--',color=rust,label='外推')
        ax.axhline(0,color=ink,lw=.6)
        ax.set(title=name,xlim=(.05,1))
    fig.supxlabel('水位尺读数（m）',fontsize=10)
    fig.supylabel('流量（L/s）',fontsize=10)
    fig.legend(*axs.flat[0].get_legend_handles_labels(),loc='outside upper center',ncol=5)
    finish(fig,'07_水位流量曲线与外推')

    pred=read('predictions')
    z=pred[pred.model=='幂函数']
    dates=pd.to_datetime(z.date,utc=True)
    import matplotlib.dates as md
    fig,(ax,bx)=pair(True)
    for i,g in z.groupby((dates.diff().dt.days>60).cumsum()):
        when=dates.loc[g.index]
        ax.fill_between(when,g.lower*1000,g.upper*1000,color='#cee2f2',label='95% 预测区间' if i==0 else None)
        ax.plot(when,g.pred*1000,color=blue,label='幂函数预测' if i==0 else None)
    ax.scatter(dates,z.Q*1000,color=rust,s=20,label='测次报告值',zorder=3)
    ax.set(title='（a）后期验证',ylabel='流量（L/s）')
    ax.legend(loc='lower right',bbox_to_anchor=(1,1),ncol=3)
    bx.axhline(0,color=ink,lw=.8)
    bx.vlines(dates,0,z.residual*1000,color=np.where(z.residual>0,rust,teal),lw=3)
    bx.set(title='（b）验证残差   /   报告值减去预测值',ylabel='残差（L/s）')
    for a in (ax,bx):
        a.xaxis.set_major_formatter(md.DateFormatter('%Y-%m'))
        a.xaxis.set_major_locator(md.MonthLocator(interval=2))
    finish(fig,'08_时间验证与预测残差')

    fig,(ax,bx)=pair()
    data=read('manual')
    t=data.query("method=='辛普森' and n==16")
    limit=max(t.official.max(),t.Q.max())*1050
    ax.plot([-5,limit],[-5,limit],ls='--',lw=1,color=ink,label='一致线')
    for j,(label,g) in enumerate(t.groupby('model')):
        ax.scatter(g.official*1000,g.Q*1000,s=18,color=colors[2*j],alpha=.7,
                   marker=['o','+'][j],label=label)
    ax.set(xlabel='测次报告值（L/s）',ylabel='计算流量（L/s）',title='（a）人工断面流量对照')
    ax.legend(loc='upper left')
    for j,(label,g) in enumerate(data[data.model=='自然样条'].groupby('method',sort=False)):
        pivot=g.pivot(index='id',columns='n',values='Q')
        diff=pivot.diff(axis=1).abs().mean().iloc[1:]*1000
        bx.semilogy([0,1,2],np.maximum(diff,1e-12),marker='os^D'[j],color=colors[j],label=label)
    bx.set_xticks([0,1,2],['2 → 4','4 → 8','8 → 16'])
    bx.set(xlabel='相邻测点间的子区间数',ylabel='平均绝对流量变化（L/s）',title='（b）自然样条重构下的网格加密')
    bx.legend(ncol=2)
    fig.supxlabel('高斯求积与样条积分的变化低于显示下限时，按 $10^{-12}$ L/s 绘制。',fontsize=9)
    finish(fig,'09_人工流量对照与网格加密')

