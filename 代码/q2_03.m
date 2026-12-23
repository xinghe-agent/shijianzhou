function R=q2_03
% 结果：results/q2_03.csv；Result/Row/Field/Value/Type 为类别、记录号、指标、数值及类型。
% 问题二：独立运行，读取原始数据并输出 CSV；绘图请运行绘图目录中的 figXX.m。
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results');
if ~isfolder(out),mkdir(out);end
rng(20261223,'twister');
S=readtable(fullfile(root,'数据集','data2','surveys.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
P=readtable(fullfile(root,'数据集','data2','cross_section_points.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
A=readtable(fullfile(root,'数据集','data2','adcp_cells.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
assert(numel(unique(S.survey_id))==height(S));
assert(all(ismember(P.survey_id,S.survey_id)) && all(ismember(A.survey_id,S.survey_id)));
R=river_matlab_q3(S,out);
fprintf("q2_03 完成。\n");
end
function R=river_matlab_q3(S,out)
% 子问题三：按时间验证四类水位—流量模型，块自助法构造预测区间。
rng(157,'twister');B=500;L=8;
S=sortrows(S,'datetime_utc');
issue=S.sampling_issue;issue(ismissing(issue))="";
ok=S.has_stage_discharge==1 & S.discharge_m3s>=0 & issue~="location dry" & S.gauge_id=="ARIK.AOS.gauge" & S.measurement_location=="ARIK.AOS.discharge";
T=S(ok,:);year=str2double(extractBefore(T.datetime_utc,5));train=year<2023;
x=T.stage_m(train);y=T.discharge_m3s(train);z=T.stage_m(~train);observed=T.discharge_m3s(~train);n=numel(x);
grid=linspace(min(x),max(x),201)';ext=linspace(max(x),max(x)+.2,51)';zz=[z;grid];
ix=zeros(n,B);
for k=1:B
 starts=randi(n-L+1,ceil(n/L),1);a=starts+(0:L-1);a=reshape(a',[],1);ix(:,k)=a(1:n);
end
[~,near]=sort(abs(zz-x'),2);near=near(:,1:min(25,n));
rows={};tune={};predrows={};curverows={};models=cell(4,1);
names=["线性","幂函数","多项式","平滑样条"];
candidates={1,0,[2 3],[.00001 .0001 .001 .01 .1 1]};
for k=1:4
 options=candidates{k};scores=zeros(size(options));
 for ci=1:numel(options)
  err=[];edges=round(linspace(floor(n/2)+1,n+1,5));
  for j=1:4
   v=edges(j):edges(j+1)-1;f=fitmodel(x(1:v(1)-1),y(1:v(1)-1),k,options(ci));
   err=[err;predict(f,x(v))-y(v)]; %#ok<AGROW>
  end
  scores(ci)=sqrt(mean(err.^2));tune(end+1,:)={names(k),options(ci),scores(ci)}; %#ok<AGROW>
 end
 [~,best]=min(scores);param=options(best);f=fitmodel(x,y,k,param);models{k}=f;
 pred=predict(f,z);res=y-predict(f,x);samples=zeros(numel(zz),B);
 for b=1:B
  ff=fitmodel(x(ix(:,b)),y(ix(:,b)),k,param);
  sampleindex=near(sub2ind(size(near),(1:numel(zz))',randi(size(near,2),numel(zz),1)));
  samples(:,b)=predict(ff,zz)+res(sampleindex);
 end
 q=rn_quantile(samples',[.025,.975]);lo=q(1,:)';hi=q(2,:)';nv=numel(z);
 e=observed-pred;covered=observed>=lo(1:nv)&observed<=hi(1:nv);
 rows(end+1,:)={names(k),param,n,nv,sqrt(mean(e.^2)),mean(abs(e)),mean(e),mean(covered),min(x),max(x)}; %#ok<AGROW>
 test=T(~train,:);
 for j=1:nv,predrows(end+1,:)={names(k),test.survey_id(j),test.datetime_utc(j),z(j),observed(j),pred(j),e(j),lo(j),hi(j),covered(j)};end %#ok<AGROW>
 yy=predict(f,[grid;ext]);
 for j=1:numel(yy)
  if j<=numel(grid),lower=lo(nv+j);upper=hi(nv+j);else,lower=NaN;upper=NaN;end
  hh=[grid;ext];curverows(end+1,:)={names(k),hh(j),yy(j),lower,upper,j>numel(grid)}; %#ok<AGROW>
 end
 fprintf('水位拟合 %s: RMSE %.4f L/s, 参数 %.6g\n',names(k),sqrt(mean(e.^2))*1000,param);
end
rating=cell2table(rows,'VariableNames',{'Model','Parameter','TrainN','TestN','RMSE','MAE','Bias','Coverage','Hmin','Hmax'});
rolling=cell2table(tune,'VariableNames',{'Model','Parameter','RMSE'});
predictions=cell2table(predrows,'VariableNames',{'Model','ID','Date','H','Q','Predicted','Residual','Lower','Upper','Covered'});
curves=cell2table(curverows,'VariableNames',{'Model','H','Q','Lower','Upper','Extrapolation'});
rn_saveT(out,"rating",rating);rn_saveT(out,"rolling",rolling);rn_saveT(out,"predictions",predictions);rn_saveT(out,"curves",curves);
rn_saveT(out,"rating_data",T);
R=struct('rating',rating,'rolling',rolling,'predictions',predictions,'curves',curves,'models',{models},'data',T,'train',train);
end
function f=fitmodel(x,y,kind,param)
f=struct('kind',kind);
switch kind
 case {1,3}
  [f.p,~,f.mu]=polyfit(x,y,param);
 case 2
  upper=min(0,min(x)-.001);
  h=fminbnd(@(h)inner(h,x,y),-1,upper,optimset('TolX',1e-7,'Display','off'));
  b=fminbnd(@(b)loss(h,b,x,y),.05,6,optimset('TolX',1e-7,'Display','off'));
  [~,alpha]=loss(h,b,x,y);f.h=h;f.b=b;f.alpha=alpha;
 case 4
  [xx,~,ix]=unique(x);weight=accumarray(ix,1);yy=accumarray(ix,y)./weight;
  f.pp=csaps(xx,yy,1/(1+param),[],weight);
end
end
function val=inner(h,x,y)
[~,val]=fminbnd(@(b)loss(h,b,x,y),.05,6,optimset('TolX',1e-7,'Display','off'));
end
function [val,alpha]=loss(h,b,x,y)
w=(x-h).^b;alpha=max(1e-12,(w'*y)/(w'*w));val=sum((y-alpha*w).^2);
end
function y=predict(f,x)
switch f.kind
 case {1,3},y=polyval(f.p,x,[],f.mu);
 case 2,y=f.alpha*max(x-f.h,0).^f.b;
 case 4,y=fnval(f.pp,x)';y=y(:);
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
