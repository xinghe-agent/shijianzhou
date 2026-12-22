classdef RiverNumerics
% 公共数值方法。长度m，速度m/s，流量m^3/s；仅读取data2原始CSV。
methods(Static)
function [x,w]=quad(n,method)
    persistent cache
    if isempty(cache),cache=containers.Map;end
    key=sprintf('%s_%d',method,n);
    if isKey(cache,key),v=cache(key);x=v{1};w=v{2};return;end
    assert(mod(n,2)==0);
    x=(0:n)'/n;w=ones(n+1,1);w(2:end-1)=2;
    switch string(method)
        case "Simpson",w(2:2:end-1)=4;w=w/(3*n);
        case "Trapezoid",w=w/(2*n);
        case "Gauss"
            g=[-sqrt(3/5),0,sqrt(3/5)];
            x=reshape(((0:n-1)'+(g+1)/2)',[],1)/n;
            w=repmat([5;8;5]/(18*n),n,1);
        case "Spline"
            % 对每个节点的基向量建立非扭结样条，并逐段精确积分。
            w=zeros(n+1,1);
            for k=1:n+1
                y=zeros(1,n+1);y(k)=1;pp=spline(x,y);
                c=pp.coefs;d=diff(pp.breaks)';powers=pp.order:-1:1;
                w(k)=sum(sum(c.*(d.^powers)./powers,2));
            end
    end
    assert(abs(sum(w)-1)<1e-10);cache(key)={x,w};
end
function pp=natural(x,y)
    x=x(:);y=y(:);n=numel(x);h=diff(x);
    M=zeros(n,1);
    if n>2
        A=diag(2*(h(1:end-1)+h(2:end)));
        if n>3,A=A+diag(h(2:end-1),1)+diag(h(2:end-1),-1);end
        M(2:end-1)=A\(6*diff(diff(y)./h));
    end
    c=[diff(M)./(6*h),M(1:end-1)/2,diff(y)./h-h.*(2*M(1:end-1)+M(2:end))/6,y(1:end-1)];
    pp=mkpp(x',c);
end
function [Q,exact]=manual(d,method,n)
    [t,w]=RiverNumerics.quad(n,method);dx=diff(d.x);
    X=d.x(1:end-1)+dx*t';
    H=interp1(d.x,d.h,X,'linear');V=interp1(d.x,d.v,X,'linear');
    Q=sum(dx.*((H.*V)*w));
    exact=sum(dx/6.*(2*d.h(1:end-1).*d.v(1:end-1)+d.h(1:end-1).*d.v(2:end)+d.h(2:end).*d.v(1:end-1)+2*d.h(2:end).*d.v(2:end)));
end
function [d,reason,ratio]=recover(t)
    d=[];ratio=NaN;reason="通过";
    t=sortrows(t,{'ensemble','cell'});[~,ii]=unique(t.ensemble,'stable');r=t(ii,:);
    dt=r.ensemble_duration_s;
    if r.ensemble(1)==1 && isnan(dt(1)),dt(1)=0;end
    if r.ensemble(1)~=1 || any(diff(r.ensemble)~=1) || any(~isfinite(dt))
        reason="航迹时段缺失";return;
    end
    b=[r.boat_east_velocity_mps,r.boat_north_velocity_mps];
    if any(~isfinite(b),'all'),reason="船速缺失";return;end
    pos=cumsum(b.*dt,1);[~,sv,vec]=svd(pos-mean(pos),0);ratio=sv(2,2)/sv(1,1);
    if ratio>.15,reason="航迹偏离直线";return;end
    e=vec(:,1);
    if ((pos(end,:)-pos(1,:))*e>0)~=(r.start_bank(1)=="Left"),e=-e;end
    ok=t.passes_all_qrev_filters==1 & t.above_sidelobe_limit==1 & t.selected_transect==1 & t.coordinate_system=="Earth";
    ok=ok & all(isfinite([t.east_velocity_mps,t.north_velocity_mps,t.water_depth_m,t.cell_depth_m]),2);
    g=t(ok,:);normal=[-e(2);e(1)];v=[g.east_velocity_mps,g.north_velocity_mps]*normal;
    if mean(v)<0,normal=-normal;v=-v;end
    x=pos*e;x=x-min(x)+r.left_bank_gap_m(1);B=max(x)+r.right_bank_gap_m(1);
    d=struct('x',x(g.ensemble),'h',g.water_depth_m,'a',g.cell_depth_m./g.water_depth_m,'v',v,'B',B,'normal',normal);
end
function f=field(d)
    [xx,ii,kk]=unique(d.x);hh=d.h(ii);
    f=struct('xx',xx,'hh',hh,'lo',accumarray(kk,d.a,[],@min),'hi',accumarray(kk,d.a,[],@max),'d',d);
    [points,~,group]=unique([d.x,d.h.*d.a],'rows');
    values=accumarray(group,d.v,[],@mean);
    f.F=scatteredInterpolant(points(:,1),points(:,2),values,'linear','none');
end
function [H,V,mask]=sample(f,X,A,flat)
    if nargin<4,flat=false;end
    X=X(:)';A=A(:);Y=min(max(X,f.xx(1)),f.xx(end));
    H=interp1([0;f.xx;f.d.B],[0;f.hh;0],X,'linear');
    L=interp1(f.xx,f.lo,Y);R=interp1(f.xx,f.hi,Y);dep=interp1(f.xx,f.hh,Y);
    P=min(max(A,L),R);YY=repmat(Y,numel(A),1);V=f.F(YY,P.*dep);
    mask=A>=L & A<=R & X==Y & isfinite(V);
    bad=~isfinite(V);
    for j=find(any(bad,1))
        [~,k]=min(abs(f.xx-Y(j)));ix=f.d.x==f.xx(k);
        [az,order]=sort(f.d.a(ix));vz=f.d.v(ix);vz=vz(order);
        [az,ia]=unique(az);vz=vz(ia);
        if numel(az)>1,V(bad(:,j),j)=interp1(az,vz,P(bad(:,j),j),'linear','extrap');
        else,V(bad(:,j),j)=vz;end
    end
    if ~flat,V=V.*min(1,(1-A)./max(1-R,1e-12));end
end
function [Q,observed]=flux(f,method,n,m,flat)
    if nargin<5,flat=false;end
    [x,w]=RiverNumerics.quad(n,method);[a,b]=RiverNumerics.quad(m,method);
    [h,v,mask]=RiverNumerics.sample(f,x*f.d.B,a,flat);
    q=b.*v.*(f.d.B*w'.*h);Q=sum(q,'all');observed=sum(q(mask));
end
function q=quantile(x,p)
    % NumPy linear分位数定义，避免不同软件默认定义的差异。
    x=sort(x,1);n=size(x,1);r=1+(n-1)*p(:);lo=floor(r);hi=ceil(r);w=r-lo;
    q=(1-w).*x(lo,:)+w.*x(hi,:);
end
function saveT(out,name,T)
    writetable(T,fullfile(out,name+".csv"),'Encoding','UTF-8');
end
end
end
