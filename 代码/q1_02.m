function output=q1_02(N)
% 结果：results/q1_02.csv；Result/Row/Field/Value/Type 为类别、记录号、指标、数值及类型。
%Q1_02 子问题二，不绘图。运行 q1_02 或 q1_02(100)。
% 五折外层验证+训练集内留出法选参，原始有效样本评分。
% 默认100次蒙特卡洛为初步区间估计；可增加N检查分位数稳定性。
% 结果均写入results/q1_02.csv，不会覆盖子问题一输出。仅依赖MATLAB基本功能。
if nargin<1, N=100; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',2});
maxNumCompThreads(4); rng(20261221,'twister');
root=fileparts(fileparts(mfilename('fullpath'))); out=fullfile(root,'results');
if ~isfolder(out), mkdir(out); end
folder=fullfile(root,'数据集','data1');
C=readtable(fullfile(folder,'collar.csv'),TextType='string');
L=readtable(fullfile(folder,'litho.csv'),TextType='string');
A=readtable(fullfile(folder,'assay.csv'),TextType='string');
d=ore_model(C,L,A,struct('prepareOnly',true));
fold=zeros(height(C),1); fold(randperm(height(C)))=mod(0:height(C)-1,5)+1;
features={d.xy,d.xy(d.complete,:),d.xyz,d.xyz(d.valid,:)};
values={d.top,d.thickness(d.complete),d.density,d.originalGrade(d.valid)};
groups={(1:height(C))',find(d.complete),d.hole,d.hole(d.valid)};
candidates={[60;90;120;150],[40;65;90;120], ...
    [40 40 1.5;40 40 2.5;80 80 1.5;80 80 2.5], ...
    [40 40 1.5;40 40 2.5;80 80 1.5;80 80 2.5]};
names=["Top";"Thickness";"Density";"GradeFraction"];
cv=[]; scales=cell(4,1); errors=cell(4,1);
if isempty(cv)
    metrics=zeros(4,3); records=cell(4,1);
    for v=1:4
        fprintf('\n交叉验证 %s（%d个有效样本）\n',names(v),numel(values{v}));
        [errors{v},scales{v},records{v}]=nestedCV(features{v},values{v},fold(groups{v}),candidates{v});
        metrics(v,:)=[sqrt(mean(errors{v}.^2)),mean(errors{v}),std(errors{v})];
    end
    cv=table(names,metrics(:,1),metrics(:,2),metrics(:,3), ...
        VariableNames={'Variable','RMSE','MeanError','ErrorStd'});

end
record_table(cv,fullfile(out,'cross_validation.csv')); disp(cv)
opt=struct('topScale',scales{1},'thicknessScale',scales{2}, ...
    'attributeScale',scales{3},'gradeScale',scales{4},'gridStep',20,'heightStep',2,'verbose',false);
% 以验证选定尺度重建、补全厚度，作为全部模拟共同的基准数据。
base=ore_model(C,L,A,opt); d=base.data; opt.data=d;
record_table(base.summary,fullfile(out,'baseline.csv'));
% 同类样本遮蔽试验：随机遮蔽10%有效品位，使用原三条规则补全。
savedState=rng; rng(20261222,'twister');
valid=find(d.valid); masked=valid(randperm(numel(valid),max(30,round(0.1*numel(valid)))));
observed=d.originalGrade; observed(masked)=nan;
[filled,how]=fillGrade(observed,d.hole,d.layer,d.depth);
imputeError=filled(masked)-d.originalGrade(masked);
gradeSigma=std(imputeError); sigmaByMethod=repmat(gradeSigma,3,1);
for t=1:3
    e=imputeError(how(masked)==t); if numel(e)>=2, sigmaByMethod(t)=std(e); end
end
[~,originalMethod]=fillGrade(d.originalGrade,d.hole,d.layer,d.depth);
% 厚度遮蔽仅使用完整孔，避免把未钻穿厚度当作真值。
complete=find(d.complete); maskedH=complete(randperm(numel(complete),max(10,round(.1*numel(complete)))));
trainH=setdiff(complete,maskedH);
predH=rbfPredict(d.xy(trainH,:),d.thickness(trainH),d.xy(maskedH,:),scales{2});
thicknessSigma=std(predH-d.thickness(maskedH)); rng(savedState);
sigma=struct('top',cv.ErrorStd(1)*ones(size(d.top)), ...
    'thickness',cv.ErrorStd(2)*ones(size(d.thickness)), ...
    'density',cv.ErrorStd(3)*ones(size(d.density)), ...
    'grade',cv.ErrorStd(4)*ones(size(d.grade)));
sigma.thickness(~d.complete)=thicknessSigma;
missing=find(~d.valid);
for j=missing', sigma.grade(j)=sigmaByMethod(originalMethod(j)); end
imputation=table(["GradeLinear";"GradeNearest";"GradeLayerMean";"Thickness"], ...
    [sigmaByMethod;thicknessSigma],VariableNames={'Method','ErrorStd'});
record_table(imputation,fullfile(out,'imputation_error.csv'));
% 非负厚度；未钻穿孔保留已揭露厚度下界。采样位置固定，输入独立扰动。
original=ore_model(C,L,A,struct('prepareOnly',true));
lower=zeros(size(d.thickness)); lower(~d.complete)=original.thickness(~d.complete);
mc=nan(N,3); diagnostics=nan(N,4); rng(20261223,'twister');
start=1;
fprintf('\n蒙特卡洛模拟 N=%d，网格20 m，高程步长2 m\n',N);
for k=start:N
    draw=d;
    draw.top=d.top+sigma.top.*randn(size(d.top));
    draw.thickness=drawBounded(d.thickness,sigma.thickness,max(lower,realmin),inf);
    draw.density=drawBounded(d.density,sigma.density,realmin,inf);
    draw.grade=drawBounded(d.grade,sigma.grade,0,1);
    options=opt; options.data=draw;
    r=ore_model(C,L,A,options);
    mc(k,:)=r.summary{2,2:4};
    diagnostics(k,:)=[r.attributeRange(1,:),r.attributeRange(2,:)];


    if mod(k,5)==0 || k==N, fprintf('已完成 %d/%d 次\n',k,N); end
end
limits=percentile(mc,[.025 .975]);
summary=table(["Volume_m3";"Mass_t";"Nickel_t"],mean(mc,1)',std(mc,0,1)', ...
    limits(1,:)',limits(2,:)',std(mc,0,1)'/sqrt(N), ...
    VariableNames={'Quantity','Mean','Std','Lower95','Upper95','MeanMCSE'});
record_table(summary,fullfile(out,'uncertainty.csv'));
record_table(array2table(mc,VariableNames={'Volume_m3','Mass_t','Nickel_t'}),fullfile(out,'mc_samples.csv'));
record_table(array2table(diagnostics,VariableNames={'MinDensity','MinGrade','MaxDensity','MaxGrade'}),fullfile(out,'mc_attribute_ranges.csv'));
% 独立改变水平和垂直分辨率，使用一致高程上下限。
fprintf('\n积分加密检验\n');
fineopt=opt; fineopt.gridStep=5; fineopt.heightStep=.5;
fine=ore_model(C,L,A,fineopt);
bounds=fine.zBounds+[-10 10];
configs=[20 .5;10 .5;5 .5;5 2;5 1]; refinements=cell(5,1); rows=[];
for j=1:size(configs,1)
    o=opt; o.gridStep=configs(j,1); o.heightStep=configs(j,2); o.zBounds=bounds;
    refinements{j}=ore_model(C,L,A,o); r=refinements{j};
    rows=[rows;repmat(configs(j,:),2,1),r.summary{:,2:4}]; %#ok<AGROW>
    fprintf('完成网格%g m，高程步长%g m\n',configs(j,:));
end
refinement=array2table(rows,VariableNames={'GridStep_m','HeightStep_m','Volume_m3','Mass_t','Nickel_t'});
refinement.Method=repmat(["Trapezoid";"Simpson"],5,1);
record_table(refinement,fullfile(out,'refinement.csv'));
% 三档差分的比率仅作表观阶数诊断，不将不规则差分解释为理论收敛阶。
orders=zeros(4,5); row=0;
for mode=1:2
    if mode==1, ids=[1 2 3]; else, ids=[4 5 3]; end
    for method=1:2
        vals=cellfun(@(i)i.summary{method,2},refinements(ids));
        d1=vals(1)-vals(2); d2=vals(2)-vals(3); row=row+1;
        orders(row,:)=[mode,method,d1,d2,log2(abs(d1/d2))];
    end
end
orderTable=array2table(orders,VariableNames={'Axis_1Grid_2Height','Method_1Trap_2Simpson','CoarseDifference','FineDifference','ApparentOrder'});
record_table(orderTable,fullfile(out,'apparent_orders.csv'));
% RBF和全样本IDW使用完全相同的补全数据、凸包、网格和高程范围。
fprintf('\nRBF / IDW 对比\n');
compareopt=opt; compareopt.gridStep=10; compareopt.heightStep=1;
rbf=ore_model(C,L,A,compareopt); compareopt.method='IDW'; idw=ore_model(C,L,A,compareopt);
shared=[min(rbf.zBounds(1),idw.zBounds(1)),max(rbf.zBounds(2),idw.zBounds(2))];
compareopt.zBounds=shared;
if ~isequal(idw.zBounds,shared), idw=ore_model(C,L,A,compareopt); end
compareopt.method='RBF'; if ~isequal(rbf.zBounds,shared), rbf=ore_model(C,L,A,compareopt); end
comparison=[rbf.summary;idw.summary]; comparison.Interpolator=["RBF";"RBF";"IDW";"IDW"];
record_table(comparison,fullfile(out,'rbf_idw.csv'));
output=struct('cv',cv,'scales',{scales},'sigma',sigma,'N',N,'uncertainty',summary, ...
    'refinement',refinement,'orders',orderTable,'comparison',comparison,'diagnostics',diagnostics);
disp(summary); disp(comparison);
fprintf('子问题二已全部完成，输出目录 %s\n',out);
end

function [error,scale,record]=nestedCV(x,y,fold,candidates)
% 外层测试不参与选参；内层从另外四折中取一折调参。
c=size(candidates,1); inner=inf(5,c); predictions=nan(numel(y),c);
for k=1:c
    K=kernel(x,x,candidates(k,:));
    for f=1:5
        test=fold==f; tuning=fold==mod(f,5)+1; train=~test;
        core=train & ~tuning;
        try
            alpha=solve(K(core,core),y(core));
            predicted=mean(y(core))+K(tuning,core)*alpha;
            inner(f,k)=mean((predicted-y(tuning)).^2);
            alpha=solve(K(train,train),y(train));
            predictions(test,k)=mean(y(train))+K(test,train)*alpha;
        catch e
            warning('q2:Candidate','候选参数失败: %s',e.message);
        end
    end
    fprintf('候选尺度 %s 验证完成\n',mat2str(candidates(k,:)));
end
error=nan(size(y));
for f=1:5
    [score,k]=min(inner(f,:)); assert(isfinite(score),'所有候选参数均失败。');
    test=fold==f; error(test)=predictions(test,k)-y(test);
end
assert(all(isfinite(error)),'交叉验证预测不完整。');
% 最终参数在全部原始数据上用五折分数选择，与嵌套外层评分分开。
score=mean((predictions-y).^2,1); score(~isfinite(score))=inf;
[~,k]=min(score); scale=candidates(k,:);
record=struct('innerMSE',inner,'candidateCV',score,'chosenScale',scale);
end

function alpha=solve(K,y)
[R,p]=chol(K,'lower'); assert(p==0,'RBF矩阵非正定。');
alpha=R'\(R\(y-mean(y)));
end

function pred=rbfPredict(x,y,q,scale)
alpha=solve(kernel(x,x,scale),y); pred=mean(y)+kernel(q,x,scale)*alpha;
end

function K=kernel(x,y,scale)
x=x./scale; y=y./scale; d=zeros(size(x,1),size(y,1));
for k=1:size(x,2), d=d+(x(:,k)-y(:,k)').^2; end
K=exp(-d);
end

function [g,method]=fillGrade(g,hole,layer,depth)
valid=isfinite(g); source=g; method=zeros(size(g));
for j=find(~valid)'
    same=find(valid & hole==hole(j) & layer==layer(j));
    up=same(depth(same)<depth(j)); down=same(depth(same)>depth(j));
    if ~isempty(up) && ~isempty(down)
        [~,u]=max(depth(up)); [~,v]=min(depth(down)); a=up(u); b=down(v);
        g(j)=source(a)+(source(b)-source(a))*(depth(j)-depth(a))/(depth(b)-depth(a)); method(j)=1;
    elseif ~isempty(same)
        [~,k]=min(abs(depth(same)-depth(j))); g(j)=source(same(k)); method(j)=2;
    else
        g(j)=mean(source(valid & layer==layer(j))); method(j)=3;
    end
end
assert(all(isfinite(g)),'同层无可用于补全的数据。');
end

function x=drawBounded(mu,sigma,lo,hi)
x=mu+sigma.*randn(size(mu)); bad=x<lo | x>hi;
while any(bad)
    x(bad)=mu(bad)+sigma(bad).*randn(sum(bad),1);
    bad=x<lo | x>hi;
end
end

function q=percentile(x,p)
% 线性插值经验分位数，无需统计工具箱。
x=sort(x,1); q=zeros(numel(p),size(x,2));
for j=1:numel(p)
    rank=1+(size(x,1)-1)*p(j); a=floor(rank); b=ceil(rank);
    q(j,:)=x(a,:)+(rank-a)*(x(b,:)-x(a,:));
end
end

function result = ore_model(C,L,A,opt)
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
