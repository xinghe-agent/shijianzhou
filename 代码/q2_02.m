function R=q2_02
% 结果：results/q2_02.csv；Result/Row/Field/Value/Type 为类别、记录号、指标、数值及类型。
% 问题二：独立运行，读取原始数据并输出 CSV；绘图请运行绘图目录中的 figXX.m。
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');
if ~isfolder(out),mkdir(out);end
rng(20261223,'twister');
S=readtable(fullfile(root,'数据集','data2','surveys.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
P=readtable(fullfile(root,'数据集','data2','cross_section_points.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
A=readtable(fullfile(root,'数据集','data2','adcp_cells.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
assert(numel(unique(S.survey_id))==height(S));
assert(all(ismember(P.survey_id,S.survey_id)) && all(ismember(A.survey_id,S.survey_id)));
R1=river_matlab_q1(S,P,A,out);
R=river_matlab_q2(R1,out);
fprintf("q2_02 完成。\n");
end
function R=river_matlab_q1(S,P,A,out)
% 子问题一：线性重构、四种积分、参考算例和网格加密。
methods=["Trapezoid","Simpson","Gauss","Spline"];rows={};audit={};
hand=containers.Map;boats=containers.Map;ids=unique(P.survey_id);
for k=1:numel(ids)
 t=sortrows(P(P.survey_id==ids(k),:),'distance_m');
 d=struct('x',t.distance_m-t.distance_m(1),'h',t.depth_m,'v',t.mean_velocity_mps);
 ok=all(t.basic_valid==1) && all(diff(d.x)>0) && d.h(1)==0 && d.h(end)==0;
 audit(end+1,:)={ids(k),height(t),sum(t.basic_valid==1),string(ok),NaN}; %#ok<AGROW>
 if ~ok,continue;end
 hand(char(ids(k)))=d;official=S.discharge_m3s(S.survey_id==ids(k));
 for method=methods
  for n=[2,4,8,16]
   tt=tic;[q,exact]=rn_manual(d,method,n);seconds=toc(tt);
   rows(end+1,:)={ids(k),method,n,q,exact,official,abs(q-exact),q-official,seconds}; %#ok<AGROW>
  end
 end
end
manual=cell2table(rows,'VariableNames',{'ID','Method','N','Q','Exact','Official','IntegrationError','Difference','Seconds'});
rn_saveT(out,"manual",manual);fprintf('人工断面完成：%d\n',hand.Count);
rows={};ids=unique(A.transect_id);
for k=1:numel(ids)
 t=A(A.transect_id==ids(k),:);[d,reason,ratio]=rn_recover(t);
 nv=0;if ~isempty(d),nv=numel(d.v);end
 audit(end+1,:)={ids(k),height(t),nv,reason,ratio}; %#ok<AGROW>
 if isempty(d),continue;end
 boats(char(ids(k)))=d;f=rn_field(d);
 sid=t.survey_id(1);official=S.discharge_m3s(S.survey_id==sid);
 for method=methods
  for n=[40,80,160,320]
   tt=tic;[q,obs]=rn_flux(f,method,n,n/5);seconds=toc(tt);
   rows(end+1,:)={ids(k),sid,method,n,n/5,q,obs,q-obs,official,seconds}; %#ok<AGROW>
  end
 end
 fprintf('航次 %s 完成\n',ids(k));
end
adcp=cell2table(rows,'VariableNames',{'ID','Survey','Method','N','M','Q','Observed','Fill','Official','Seconds'});
rn_saveT(out,"adcp",adcp);
audit=cell2table(audit,'VariableNames',{'ID','Raw','Valid','Status','AxisRatio'});rn_saveT(out,"audit",audit);
rows={};
for kind=["Polynomial","Exponential","Reconstructed"]
 for method=methods
  prev=NaN;
  for n=[2,4,8,16,32,64]
   [x,w]=rn_quad(n,method);h=4*x.*(1-x);
   if kind=="Polynomial",truth=1/3;q=(w'*(1-x))*(w'*h);
   elseif kind=="Exponential",truth=2*(3-exp(1));q=(w'*(1-x))*(w'*(h.*exp(x)));
   else
    z=(0:n)'/n;d=struct('x',z,'h',4*z.*(1-z),'v',exp(z)/2);
    truth=2*(3-exp(1));q=rn_manual(d,method,4);
   end
   er=abs(q-truth);order=NaN;if min(er,prev)>1e-13 && isfinite(prev),order=log2(prev/er);end
   rows(end+1,:)={kind,method,n,q,truth,er,order};prev=er; %#ok<AGROW>
  end
 end
end
benchmark=cell2table(rows,'VariableNames',{'Case','Method','N','Q','Exact','Error','Order'});
rn_saveT(out,"benchmark",benchmark);
R=struct('manual',manual,'adcp',adcp,'audit',audit,'benchmark',benchmark,'hand',hand,'boats',boats);
end

function R=river_matlab_q2(R1,out)
% 子问题二：蒙特卡洛误差传播与等预算布点比较。
rng(20261223,'twister');N=400;reps=100;
hand=R1.hand('ARIK_179');boat=R1.boats('ARIK_131_T02');
labels=["坐标","水深","流速","联合减半","联合","联合加倍","共享水深偏差","共享流速偏差"];
scales=[.005 0 0 0 0;0 .005 0 0 0;0 0 .01 0 0;.0025 .0025 .005 0 0;.005 .005 .01 0 0;.01 .01 .02 0 0;.005 .005 .01 .005 0;.005 .005 .01 0 .01];
rows={};draws={};
for isboat=0:1
 if isboat,d=boat;id="ARIK_131_T02";else,d=hand;id="ARIK_179";end
 for c=1:numel(labels)
  q=zeros(N,1);
  for k=1:N,q(k)=perturb(d,scales(c,:));end
  interval=rn_quantile(q,[.025,.975]);
  rows(end+1,:)={id,labels(c),N,mean(q),std(q),interval(1),interval(2),std(q)/sqrt(N)}; %#ok<AGROW>
  draws{end+1}=q; %#ok<AGROW>
  fprintf('蒙特卡洛 %s %s 完成，均值 %.6f\n',id,labels(c),mean(q));
 end
end
uncertainty=cell2table(rows,'VariableNames',{'ID','Case','N','Mean','Std','Lower','Upper','MCSE'});
rn_saveT(out,"uncertainty",uncertainty);
sample=reshape(repmat((1:N)',1,numel(draws)),[],1);
Q=vertcat(draws{:});
ID=repelem(uncertainty.ID,N); Case=repelem(uncertainty.Case,N);
record_table(table(ID,Case,sample,Q),fullfile(out,'mc_draws.csv'));
rows={};locations={};
for realdata=0:1
 if realdata
  d=boat;[xx,ii,kk]=unique(d.x);hh=d.h(ii);counts=accumarray(kk,1);pool=xx(counts>=4);
  B=d.B;left=pool(1);right=pool(end);ff=rn_field(d);ref=rn_flux(ff,'Simpson',160,32);id="ARIK_131_T02";
 else
  B=1;left=.02;right=.98;ref=1/3;id="解析断面";
 end
 X=linspace(left,right,1001)';
 if realdata,H=interp1(xx,hh,X);else,H=4*X.*(1-X);end
 for M=[24,48,96]
  n=M/4;
  for scheme=["等间距","深水加密","近岸加密","分层随机","自适应"]
   nr=1;if scheme=="分层随机",nr=reps;end
   err=zeros(nr,1);
   for r=1:nr
    chosen=[];blocks=[];rates=[];
    t=linspace(0,1,n)';
    if scheme=="自适应",t=linspace(0,1,max(4,floor(n/2)))';end
    if scheme=="近岸加密",t=(1-cos(pi*t))/2;end
    if scheme=="分层随机",t(2:end-1)=((0:n-3)'+rand(n-2,1))/(n-2);end
    if scheme=="深水加密",cdf=cumsum(H);t=(interp1(cdf/cdf(end),X,t,'linear','extrap')-left)/(right-left);t([1,end])=[0;1];end
    targets=left+t*(right-left);
    for j=1:numel(targets),addpoint(targets(j));end
    while numel(chosen)<n
     [xs,ord]=sort(chosen);score=diff(xs).*(abs(diff(rates(ord)))+1e-8);
     if realdata
      for j=1:numel(score)
       if ~any(pool>xs(j)&pool<xs(j+1)&~ismember(pool,chosen)),score(j)=-1;end
      end
     end
     [~,j]=max(score);addpoint((xs(j)+xs(j+1))/2);
    end
    assert(numel(unique(chosen))*4==M);
    dd=struct('x',blocks(:,1),'h',blocks(:,2),'a',blocks(:,3),'v',blocks(:,4),'B',B);
    estimate=rn_flux(rn_field(dd),'Simpson',160,32);
    err(r)=abs(estimate/ref-1)*100;
    if r==1 && M==48,locations(end+1,:)={id,scheme,sort(chosen)};end %#ok<AGROW>
   end
   rows(end+1,:)={id,scheme,M,nr,ref,mean(err),std(err),rn_quantile(err,.95)}; %#ok<AGROW>
   fprintf('布点 %s %s M=%d 完成\n',id,scheme,M);
  end
 end
end
design=cell2table(rows,'VariableNames',{'Case','Scheme','M','Repeats','Reference','MeanErrorPct','StdErrorPct','P95Pct'});
rn_saveT(out,"design",design);
R=struct('uncertainty',uncertainty,'draws',{draws},'design',design,'locations',{locations},'scales',scales);
 function addpoint(target)
  if realdata
   distance=abs(pool-target);distance(ismember(pool,chosen))=Inf;[~,j]=min(distance);xp=pool(j);
   available=find(d.x==xp);ix=zeros(4,1);depths=[.15,.4,.65,.9];
   for tindex=1:4
    [~,kindex]=min(abs(d.a(available)-depths(tindex)));ix(tindex)=available(kindex);available(kindex)=[];
   end
   h=d.h(ix(1));av=d.a(ix);v=d.v(ix);
  else
   xp=target;h=4*xp*(1-xp);av=[.15;.4;.65;.9];v=1-av;
  end
  chosen(end+1,1)=xp;rates(end+1,1)=h*mean(v);
  blocks=[blocks;repmat([xp,h],4,1),av,v]; %#ok<AGROW>
 end
end
function q=perturb(d,sc)
boat=isfield(d,'a');[X,ii,kk]=unique(d.x);H=d.h(ii);
if boat,B=d.B;else,B=d.x(end);end
Y=X;active=X>0&X<B;
if sc(1)>0
 bad=active;
 while any(bad),Y(bad)=X(bad)+sc(1)*randn(sum(bad),1);bad=active&(Y<=0|Y>=B);end
end
D=H;positive=H>0;bias=sc(4)*randn;
while any(H(positive)+bias<=0),bias=sc(4)*randn;end
if sc(2)>0 || sc(4)>0
 bad=positive;
 while any(bad),D(bad)=H(bad)+bias+sc(2)*randn(sum(bad),1);bad=positive&D<=0;end
end
v=d.v+sc(3)*randn(size(d.v))+sc(5)*randn;
if boat
 dd=struct('x',Y(kk),'h',D(kk),'a',d.a,'v',v,'B',B);q=rn_flux(rn_field(dd),'Simpson',160,32);
else
 [x,order]=sort(Y);dd=struct('x',x,'h',D(order),'v',v(order));q=rn_manual(dd,'Simpson',16);
end
end

function [x,w]=rn_quad(n,method)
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
function pp=rn_natural(x,y)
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
function [Q,exact]=rn_manual(d,method,n)
    [t,w]=rn_quad(n,method);dx=diff(d.x);
    X=d.x(1:end-1)+dx*t';
    H=interp1(d.x,d.h,X,'linear');V=interp1(d.x,d.v,X,'linear');
    Q=sum(dx.*((H.*V)*w));
    exact=sum(dx/6.*(2*d.h(1:end-1).*d.v(1:end-1)+d.h(1:end-1).*d.v(2:end)+d.h(2:end).*d.v(1:end-1)+2*d.h(2:end).*d.v(2:end)));
end
function [d,reason,ratio]=rn_recover(t)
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
function f=rn_field(d)
    [xx,ii,kk]=unique(d.x);hh=d.h(ii);
    f=struct('xx',xx,'hh',hh,'lo',accumarray(kk,d.a,[],@min),'hi',accumarray(kk,d.a,[],@max),'d',d);
    [points,~,group]=unique([d.x,d.h.*d.a],'rows');
    values=accumarray(group,d.v,[],@mean);
    f.F=scatteredInterpolant(points(:,1),points(:,2),values,'linear','none');
end
function [H,V,mask]=rn_sample(f,X,A,flat)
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
function [Q,observed]=rn_flux(f,method,n,m,flat)
    if nargin<5,flat=false;end
    [x,w]=rn_quad(n,method);[a,b]=rn_quad(m,method);
    [h,v,mask]=rn_sample(f,x*f.d.B,a,flat);
    q=b.*v.*(f.d.B*w'.*h);Q=sum(q,'all');observed=sum(q(mask));
end
function q=rn_quantile(x,p)
    % NumPy linear分位数定义，避免不同软件默认定义的差异。
    x=sort(x,1);n=size(x,1);r=1+(n-1)*p(:);lo=floor(r);hi=ceil(r);w=r-lo;
    q=(1-w).*x(lo,:)+w.*x(hi,:);
end
function rn_saveT(out,name,T)
    record_table(T,fullfile(out,name+".csv"),'Encoding','UTF-8');
end

function record_table(T,filename,varargin)
% One CSV per program; rows identify source table, record, field and value type.
root=fileparts(fileparts(mfilename('fullpath')));
[~,program]=fileparts(mfilename('fullpath'));
target=fullfile(root,'results',[program '.csv']);
[~,section]=fileparts(filename);
if ismember(string(section),["manual","adcp","audit","benchmark"]),return;end
N=height(T)*width(T); rows=strings(N,5); cursor=0;
for col=1:width(T)
    value=T.(T.Properties.VariableNames{col});
    kind="text";if isnumeric(value),kind="numeric";elseif islogical(value),kind="logical";end
    for row=1:height(T)
        cursor=cursor+1;
        if kind=="numeric", text=compose('%.17g',value(row));
        else, text=string(value(row,:));end
        rows(cursor,:)=[string(section),string(row),string(T.Properties.VariableNames{col}),join(text,','),kind];
    end
end
header={'Result','Row','Field','Value','Type'};
if isfile(target)
    options=detectImportOptions(target,'TextType','string');options=setvartype(options,'string');
    old=readtable(target,options); old=string(table2cell(old));
    old=old(old(:,1)~=string(section),:);rows=[old;rows];
end
writecell([header;cellstr(rows)],target,'Encoding','UTF-8');
end
