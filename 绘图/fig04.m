function fig04
% 图4：顶板高程的 RBF 插值曲面。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
read=@(n)readtable(fullfile(root,'数据集','data1',n),TextType='string');
d=q1_02(read('collar.csv'),read('litho.csv'),read('assay.csv'),struct('prepareOnly',true));
p=d.xy; ok=d.complete; h=d.thickness;
h(~ok)=max(h(~ok),rbf(p(ok,:),h(ok),65,p(~ok,:)));
assert(max(abs(rbf(p,d.top,90,p)-d.top))<1e-6 && max(abs(rbf(p,h,65,p)-h))<1e-6)
edge=p(convhull(p),:);
[X,Y]=meshgrid(0:20:ceil(max(p(:,1))),0:20:ceil(max(p(:,2))));
in=inpolygon(X,Y,edge(:,1),edge(:,2));
q=[X(in),Y(in)]; T=nan(size(X)); H=T;
T(in)=rbf(p,d.top,90,q); H(in)=max(0,rbf(p,h,65,q));
B=T-H;



for k=1
    f=figure('Visible','off','Color','w','Position',[60 60 1050 780]);
    a=axes(f,'Position',[.085 .10 .77 .82]); hold(a,'on');
    if k==1
        Z=T; values=d.top; label='顶板高程（m）'; heading='矿体顶板高程的 RBF 插值曲面';
    else
        Z=H; values=h; label='矿体厚度（m）'; heading='矿体厚度的 RBF 插值曲面';
    end
    surf(a,X,Y,Z,'FaceColor','interp','EdgeColor',[.15 .21 .26],'LineWidth',.35,'FaceAlpha',1);
    if k==1
        pts=scatter3(a,p(:,1),p(:,2),values,21,[1 .25 .12],'filled','MarkerEdgeColor','w','LineWidth',.35);
        legend(a,pts,{'钻孔顶板数据'},'Location','northwest','Box','on','Color','white','EdgeColor',[.85 .85 .85],'FontSize',12);
    else
        pts=scatter3(a,p(ok,1),p(ok,2),values(ok),21,[1 .25 .12],'filled','MarkerEdgeColor','w','LineWidth',.35);
        fillpts=scatter3(a,p(~ok,1),p(~ok,2),values(~ok),31,[.66 .08 .42],'^','filled','MarkerEdgeColor','w','LineWidth',.35);
        legend(a,[pts fillpts],{'钻穿孔厚度','未钻穿孔补全厚度'},'Location','northwest','Box','on','Color','white','EdgeColor',[.85 .85 .85],'FontSize',12);
    end
    colormap(a,parula(256)); cb=colorbar(a); cb.Label.String=label;
    set(a,'FontName','Microsoft YaHei','FontSize',12,'GridAlpha',.13);
    title(a,heading,'FontSize',13); xlabel(a,'相对东坐标（m）'); ylabel(a,'相对北坐标（m）'); zlabel(a,label);
    xlim(a,[0 1700]); ylim(a,[0 1500]); xticks(a,0:400:1600); yticks(a,0:400:1400);
    view(a,[35 28]); pbaspect(a,[1 1 .58]); grid(a,'on'); box(a,'on');
    a.Position=[.075 .10 .77 .82];
    cb.Position=[.845 .20 .023 .60];
    if k==1, filename='01a_顶板高程三维曲面'; else, filename='01b_矿体厚度三维曲面'; end
finish(f,'');
end
end

function z=rbf(p,v,s,q)
K=@(x)exp(-((x(:,1)-p(:,1)').^2+(x(:,2)-p(:,2)').^2)/s^2);
L=chol(K(p),'lower'); w=L'\(L\(v-mean(v))); z=zeros(size(q,1),1);
for k=1:3000:numel(z)
    id=k:min(k+2999,numel(z)); z(id)=mean(v)+K(q(id,:))*w;
end
end

function result = q1_02(C,L,A,opt)
%Q1_02 全局高斯RBF重建及水平截面积分，不绘图。
% 输入为collar、litho、assay三张表及参数结构体。
% 输出summary为两种积分结果，sections为逐高程积分数据。
% 网格节点取RBF预测值，三角形内线性近似顶底板以提取截面。
% 这只是几何数值离散，默认属性场使用全局RBF，method=IDW用于对比。
% prepareOnly返回预处理数据；data传入已补全或扰动数据供子问题二复用。
if nargin<4, opt=struct; end
defaults=struct('topScale',90,'thicknessScale',65, ...
    'attributeScale',[40 40 1.5],'gridStep',10,'heightStep',1);
names=fieldnames(defaults);
for i=1:numel(names)
    if ~isfield(opt,names{i}), opt.(names{i})=defaults.(names{i}); end
    validateattributes(opt.(names{i}),{'double'},{'real','finite','positive'});
end
assert(numel(opt.attributeScale)==3,'属性尺度应为三个数。');
if ~isfield(opt,'method'), opt.method='RBF'; end
if ~isfield(opt,'verbose'), opt.verbose=true; end
if ~isfield(opt,'prepareOnly'), opt.prepareOnly=false; end
if ~isfield(opt,'gradeScale'), opt.gradeScale=opt.attributeScale; end
if isfield(opt,'data')
    data=opt.data; xy=data.xy; origin=data.origin; top=data.top;
    thickness=data.thickness; complete=data.complete; depth=data.depth;
    hole=data.hole; grade=data.grade; density=data.density;
    valid=data.valid; originalGrade=data.originalGrade; layer=data.layer; A=data.A;
else
% 1. 数据关联：每个化验区间必须完整位于同孔的一个岩性区间。
assert(numel(unique(C.BHID))==height(C),'钻孔编号重复。');
[ok,hole] = ismember(A.BHID,C.BHID); assert(all(ok),'化验表存在未知钻孔。');
layer = strings(height(A),1);
for k=1:height(L)
    take = A.BHID==L.BHID(k) & A.FROM>=L.FROM(k)-1e-8 & A.TO<=L.TO(k)+1e-8;
    assert(all(layer(take)==""),'化验区间匹配了重复岩性记录。');
    layer(take)=L.LITH(k);
end
assert(all(layer~=""),'存在跨岩性边界或未匹配的化验区间，请先分段。');
keep = ismember(layer,["LIM","SAP"]);
A=A(keep,:); layer=layer(keep); hole=hole(keep);
xy=[C.XCOLLAR,C.YCOLLAR]; origin=min(xy); xy=xy-origin;
a=zeros(height(C),1); b=a;
for i=1:height(C)
    rows=L.BHID==C.BHID(i) & ismember(L.LITH,["LIM","SAP"]);
    assert(any(rows),'某钻孔缺少研究矿层。');
    intervals=sortrows([L.FROM(rows),L.TO(rows)],1);
    assert(all(abs(intervals(2:end,1)-intervals(1:end-1,2))<1e-8), ...
        'LIM与SAP不连续，不能直接合并为单层。');
    a(i)=intervals(1,1); b(i)=intervals(end,2);
end
top=C.ZCOLLAR-a; thickness=b-a; complete=b<C.TD-1e-8;
assert(all(thickness>0) && any(complete),'无有效完整矿层厚度。');
depth=(A.FROM+A.TO)/2; grade=A.NI_PCT/100; density=A.SG;
valid=isfinite(grade); originalGrade=grade;
assert(all(isfinite(density) & density>0),'密度存在缺失或非正值。');
% 2. 缺失品位补全，仅使用原始有效数据，避免递推插补。
for j=find(~valid)'
    same=find(valid & hole==hole(j) & layer==layer(j));
    below=same(depth(same)>depth(j)); above=same(depth(same)<depth(j));
    if ~isempty(above) && ~isempty(below)
        [~,p]=max(depth(above)); [~,q]=min(depth(below));
        u=above(p); v=below(q);
        grade(j)=grade(u)+(grade(v)-grade(u))*(depth(j)-depth(u))/(depth(v)-depth(u));
    elseif ~isempty(same)
        [~,p]=min(abs(depth(same)-depth(j))); grade(j)=grade(same(p));
    else
        grade(j)=mean(originalGrade(valid & layer==layer(j)));
    end
end
assert(all(isfinite(grade) & grade>=0 & grade<=1),'品位补全失败或超出范围。');
data=struct('xy',xy,'origin',origin,'top',top,'thickness',thickness, ...
    'complete',complete,'depth',depth,'hole',hole,'grade',grade, ...
    'density',density,'valid',valid,'originalGrade',originalGrade, ...
    'layer',layer,'A',A,'xyz',[xy(hole,:),C.ZCOLLAR(hole)-depth]);
end
if opt.prepareOnly, result=data; return; end
% 3. 全局RBF：先预测未钻穿厚度，再用补全数据更新厚度曲面。
fTop=fitField(xy,top,opt.topScale,opt.method);
if ~isfield(opt,'data')
    preliminary=fitRBF(xy(complete,:),thickness(complete),opt.thicknessScale);
    thickness(~complete)=max(thickness(~complete),evalRBF(preliminary,xy(~complete,:)));
end
fH=fitField(xy,thickness,opt.thicknessScale,opt.method);
xyz=data.xyz;
fAttr=fitField(xyz,[density,grade],opt.attributeScale,opt.method);
fGrade=[];
if ~isequal(opt.gradeScale,opt.attributeScale)
    fGrade=fitField(xyz,grade,opt.gradeScale,opt.method);
end
% 4. 凸包内构造网格，加入凸包顶点确保边界范围不变。
k=convhull(xy(:,1),xy(:,2)); hull=xy(k,:);
[x,y]=meshgrid(0:opt.gridStep:max(xy(:,1)),0:opt.gridStep:max(xy(:,2)));
in=inpolygon(x,y,hull(:,1),hull(:,2));
points=unique([x(in),y(in);hull(1:end-1,:)],'rows');
tri=delaunay(points); T=evalField(fTop,points);
B=T-max(evalField(fH,points),0);
lo=floor(min(B))-1; hi=ceil(max(T))+1;
if isfield(opt,'zBounds')
    assert(lo>=opt.zBounds(1) && hi<=opt.zBounds(2),'指定高程范围不足。');
    lo=opt.zBounds(1); hi=opt.zBounds(2);
end
n=ceil((hi-lo)/opt.heightStep); n=n+mod(n,2);
z=linspace(lo,hi,n+1)'; values=zeros(n+1,3);
maxTop=max(T(tri),[],2); minBottom=min(B(tri),[],2);
minAttr=[inf inf]; maxAttr=[-inf -inf];
for j=1:numel(z)
    active=find(maxTop>=z(j) & minBottom<=z(j));
    center=zeros(numel(active),2); area=zeros(numel(active),1); count=0;
    for r=active'
        ids=tri(r,:); p=[points(ids,:),T(ids),B(ids)];
        p=clipHeight(p,3,z(j),1);  % T >= z
        p=clipHeight(p,4,z(j),-1); % B <= z
        if size(p,1)<3, continue; end
        [ar,c]=polygonMoment(p(:,1:2));
        if ar<1e-10, continue; end
        count=count+1; area(count)=ar; center(count,:)=c;
    end
    area=area(1:count); center=center(1:count,:);
    if count>0
        % 高斯核按水平/垂直因子分离，按同一钻孔汇总，等价于全局求和。
        if strcmpi(opt.method,'RBF')
            w=gaussian(center,xy,opt.attributeScale(1:2));
            vz=exp(-((z(j)-xyz(:,3))/opt.attributeScale(3)).^2);
            attr=zeros(count,2);
            for c=1:2
                column=accumarray(hole,vz.*fAttr.coef(:,c),[height(C),1]);
                attr(:,c)=fAttr.mean(c)+w*column;
            end
            if ~isempty(fGrade)
                wg=gaussian(center,xy,opt.gradeScale(1:2));
                vzg=exp(-((z(j)-xyz(:,3))/opt.gradeScale(3)).^2);
                attr(:,2)=fGrade.mean+wg*accumarray(hole,vzg.*fGrade.coef,[height(C),1]);
            end
        else
            attr=evalField(fAttr,[center,repmat(z(j),count,1)]);
            if ~isempty(fGrade)
                attr(:,2)=evalField(fGrade,[center,repmat(z(j),count,1)]);
            end
        end
        minAttr=min(minAttr,min(attr,[],1)); maxAttr=max(maxAttr,max(attr,[],1));
        values(j,:)=[sum(area),area'*attr(:,1),area'*(attr(:,1).*attr(:,2))];
    end
    if opt.verbose && mod(j,50)==0, fprintf('截面 %d / %d\n',j,numel(z)); end
end
% 多边形鞋带公式是格林公式的直边积分，梯形/辛普森沿每条边均精确。
% 沿高程积分，两种公式仍分别计算。
trap=trapz(z,values,1); dz=z(2)-z(1);
simp=dz/3*(values(1,:)+values(end,:)+4*sum(values(2:2:end-1,:),1)+2*sum(values(3:2:end-2,:),1));
v=[trap;simp];
result.summary=table(["Trapezoid";"Simpson"],v(:,1),v(:,2),v(:,3),100*v(:,3)./v(:,2), ...
    VariableNames={'Method','Volume_m3','Mass_t','Nickel_t','MeanGrade_pct'});
result.sections=array2table([z,values],VariableNames={'Elevation_m','Area_m2','MassPerHeight_t_m','NickelPerHeight_t_m'});
result.hullArea=polyarea(hull(:,1),hull(:,2));
result.missingGrades=sum(~valid); result.incompleteHoles=sum(~complete);
result.attributeRange=[minAttr;maxAttr]; result.origin=origin;
result.fitResidual=[fTop.residual,fH.residual,fAttr.residual];
data.thickness=thickness; result.data=data;
result.zBounds=[lo hi];
result.gridStep=opt.gridStep; result.heightStep=dz;
result.filledSamples=table(A.BHID,A.FROM,A.TO,layer,originalGrade,grade, ...
    VariableNames={'BHID','FROM','TO','Layer','OriginalGrade','FilledGrade'});
if minAttr(1)<=0 || minAttr(2)<0 || maxAttr(2)>1
    warning('q1:Nonphysical','全局RBF出现非物理属性值，结果未作裁剪，请检查attributeRange。');
end
end

function model=fitRBF(x,y,scale)
% 常数均值 + 全局高斯基函数，不加平滑项。
persistent cache
if isempty(cache), cache={}; end
hit=0;
for j=1:numel(cache)
    if isequal(cache{j}.x,x) && isequal(cache{j}.scale,scale), hit=j; break; end
end
if hit>0
    R=cache{hit}.R;
else
    K=gaussian(x,x,scale); [R,flag]=chol(K,'lower');
    assert(flag==0,'RBF矩阵非正定，请检查重复样本或尺度参数。');
    if numel(cache)>=5, cache(1)=[]; end
    cache{end+1}=struct('x',x,'scale',scale,'R',R);
end
model.x=x; model.scale=scale; model.mean=mean(y,1);
model.coef=R'\(R\(y-model.mean));
% Cholesky因子复用仅减少重复分解，不改变全局插值模型。
model.residual=max(abs(R*(R'*model.coef)+model.mean-y),[],1);
assert(all(model.residual<1e-6),'RBF插值残差过大。');
end

function y=evalRBF(model,q)
y=zeros(size(q,1),size(model.coef,2));
for i=1:1000:size(q,1)
    ids=i:min(i+999,size(q,1));
    y(ids,:)=model.mean+gaussian(q(ids,:),model.x,model.scale)*model.coef;
end
end

function K=gaussian(x,y,scale)
x=x./scale; y=y./scale;
% 逐维距离避免大高程下平方展开的消减误差，无需统计工具箱。
d=zeros(size(x,1),size(y,1));
for c=1:size(x,2), d=d+(x(:,c)-y(:,c)').^2; end
K=exp(-d);
end

function out=clipHeight(p,col,z,sign)
% Sutherland-Hodgman半平面裁剪，插值保留顶底板高程。
out=zeros(0,4);
if isempty(p), return; end
for i=1:size(p,1)
    a=p(i,:); b=p(mod(i,size(p,1))+1,:);
    fa=sign*(a(col)-z); fb=sign*(b(col)-z);
    if fa>=0, out(end+1,:)=a; end %#ok<AGROW>
    if (fa>=0)~=(fb>=0)
        out(end+1,:)=a+fa/(fa-fb)*(b-a); %#ok<AGROW>
    end
end
end

function [area,center]=polygonMoment(p)
q=p([2:end 1],:); cross=p(:,1).*q(:,2)-q(:,1).*p(:,2);
s=sum(cross); area=abs(s)/2;
if area<1e-10, center=[0 0]; else, center=sum((p+q).*cross,1)/(3*s); end
end

function model=fitField(x,y,scale,method)
if strcmpi(method,'RBF')
    model=fitRBF(x,y,scale); model.method='RBF';
else
    assert(strcmpi(method,'IDW'),'未知插值方法。');
    model=struct('x',x,'values',y,'scale',scale,'method','IDW','residual',zeros(1,size(y,2)));
end
end

function y=evalField(model,q)
if strcmpi(model.method,'RBF'), y=evalRBF(model,q); return; end
y=zeros(size(q,1),size(model.values,2));
for i=1:256:size(q,1)
    ids=i:min(i+255,size(q,1)); d=zeros(numel(ids),size(model.x,1));
    scale=model.scale+zeros(1,size(q,2));
    for c=1:size(q,2)
        d=d+((q(ids,c)-model.x(:,c)')/scale(c)).^2;
    end
    w=1./max(d,1e-24); center=mean(model.values,1);
    prediction=center+(w*(model.values-center))./sum(w,2);
    [dist,nearest]=min(d,[],2); exact=dist<1e-24;
    prediction(exact,:)=model.values(nearest(exact),:);
    y(ids,:)=prediction;
end
end

function finish(fig,~)
here=fileparts(mfilename('fullpath'));[~,name]=fileparts(mfilename('fullpath'));
out=fullfile(fileparts(here),'论文','figures');
if ~isfolder(out),mkdir(out);end
exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','image','Resolution',300);
close(fig);
end
function fig=newfig(w,h)
fig=figure('Visible','off','Units','centimeters','Position',[2 2 w h],'Color','white');
end
