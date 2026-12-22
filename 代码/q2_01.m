function output=q2_01(N)
%Q2_01 子问题二，不绘图。运行 q2_01 或 q2_01(100)。
% 五折外层验证+训练集内留出法选参，原始有效样本评分。
% 默认100次蒙特卡洛为初步区间估计；可增加N检查分位数稳定性。
% 结果均写入temp/q2，不会覆盖子问题一输出。仅依赖MATLAB基本功能。
if nargin<1, N=100; end
validateattributes(N,{'numeric'},{'scalar','integer','>=',2});
maxNumCompThreads(4); rng(20261221,'twister');
root=fileparts(fileparts(mfilename('fullpath'))); out=fullfile(root,'temp','q2');
if ~isfolder(out), mkdir(out); end
folder=fullfile(root,'数据集','data1');
C=readtable(fullfile(folder,'collar.csv'),TextType='string');
L=readtable(fullfile(folder,'litho.csv'),TextType='string');
A=readtable(fullfile(folder,'assay.csv'),TextType='string');
d=q1_02(C,L,A,struct('prepareOnly',true));
fold=zeros(height(C),1); fold(randperm(height(C)))=mod(0:height(C)-1,5)+1;
features={d.xy,d.xy(d.complete,:),d.xyz,d.xyz(d.valid,:)};
values={d.top,d.thickness(d.complete),d.density,d.originalGrade(d.valid)};
groups={(1:height(C))',find(d.complete),d.hole,d.hole(d.valid)};
candidates={[60;90;120;150],[40;65;90;120], ...
    [40 40 1.5;40 40 2.5;80 80 1.5;80 80 2.5], ...
    [40 40 1.5;40 40 2.5;80 80 1.5;80 80 2.5]};
names=["Top";"Thickness";"Density";"GradeFraction"];
% 数据和候选参数完全一致才复用已完成的交叉验证，避免长任务重复计算。
checkpoint=fullfile(out,'cv_checkpoint.mat'); cv=[]; scales=cell(4,1); errors=cell(4,1);
if isfile(checkpoint)
    old=load(checkpoint);
    if isequaln(old.inputData,d) && isequal(old.candidates,candidates) && isequal(old.fold,fold)
        cv=old.cv; scales=old.scales; errors=old.errors;
        fprintf('复用已完成的交叉验证。\n');
    end
end
if isempty(cv)
    metrics=zeros(4,3); records=cell(4,1);
    for v=1:4
        fprintf('\n交叉验证 %s（%d个有效样本）\n',names(v),numel(values{v}));
        [errors{v},scales{v},records{v}]=nestedCV(features{v},values{v},fold(groups{v}),candidates{v});
        metrics(v,:)=[sqrt(mean(errors{v}.^2)),mean(errors{v}),std(errors{v})];
    end
    cv=table(names,metrics(:,1),metrics(:,2),metrics(:,3), ...
        VariableNames={'Variable','RMSE','MeanError','ErrorStd'});
    inputData=d; save(checkpoint,'inputData','candidates','fold','cv','scales','errors','records');
end
writetable(cv,fullfile(out,'cross_validation.csv')); disp(cv)
opt=struct('topScale',scales{1},'thicknessScale',scales{2}, ...
    'attributeScale',scales{3},'gradeScale',scales{4},'gridStep',20,'heightStep',2,'verbose',false);
% 以验证选定尺度重建、补全厚度，作为全部模拟共同的基准数据。
base=q1_02(C,L,A,opt); d=base.data; opt.data=d;
writetable(base.summary,fullfile(out,'baseline.csv'));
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
writetable(imputation,fullfile(out,'imputation_error.csv'));
% 非负厚度；未钻穿孔保留已揭露厚度下界。采样位置固定，输入独立扰动。
original=q1_02(C,L,A,struct('prepareOnly',true));
lower=zeros(size(d.thickness)); lower(~d.complete)=original.thickness(~d.complete);
mc=nan(N,3); diagnostics=nan(N,4); rng(20261223,'twister');
start=1; mcpath=fullfile(out,'mc_checkpoint.mat');
if isfile(mcpath)
    old=load(mcpath);
    if isequaln(old.baseData,d) && isequaln(old.parameters,opt) && isequaln(old.sigma,sigma)
        count=min(old.completed,N); mc(1:count,:)=old.mc(1:count,:);
        diagnostics(1:count,:)=old.diagnostics(1:count,:);
        rng(old.randomState); start=count+1;
        fprintf('从第%d次模拟继续。\n',start);
    end
end
fprintf('\n蒙特卡洛模拟 N=%d，网格20 m，高程步长2 m\n',N);
for k=start:N
    draw=d;
    draw.top=d.top+sigma.top.*randn(size(d.top));
    draw.thickness=drawBounded(d.thickness,sigma.thickness,max(lower,realmin),inf);
    draw.density=drawBounded(d.density,sigma.density,realmin,inf);
    draw.grade=drawBounded(d.grade,sigma.grade,0,1);
    options=opt; options.data=draw;
    r=q1_02(C,L,A,options);
    mc(k,:)=r.summary{2,2:4};
    diagnostics(k,:)=[r.attributeRange(1,:),r.attributeRange(2,:)];
    completed=k; randomState=rng; baseData=d; parameters=opt;
    save(mcpath,'mc','diagnostics','completed','randomState','baseData','parameters','sigma');
    if mod(k,5)==0 || k==N, fprintf('已完成 %d/%d 次\n',k,N); end
end
limits=percentile(mc,[.025 .975]);
summary=table(["Volume_m3";"Mass_t";"Nickel_t"],mean(mc,1)',std(mc,0,1)', ...
    limits(1,:)',limits(2,:)',std(mc,0,1)'/sqrt(N), ...
    VariableNames={'Quantity','Mean','Std','Lower95','Upper95','MeanMCSE'});
writetable(summary,fullfile(out,'uncertainty.csv'));
writetable(array2table(mc,VariableNames={'Volume_m3','Mass_t','Nickel_t'}),fullfile(out,'mc_samples.csv'));
writetable(array2table(diagnostics,VariableNames={'MinDensity','MinGrade','MaxDensity','MaxGrade'}),fullfile(out,'mc_attribute_ranges.csv'));
% 独立改变水平和垂直分辨率，使用一致高程上下限。
fprintf('\n积分加密检验\n');
fineopt=opt; fineopt.gridStep=5; fineopt.heightStep=.5;
fine=q1_02(C,L,A,fineopt);
bounds=fine.zBounds+[-10 10];
configs=[20 .5;10 .5;5 .5;5 2;5 1]; refinements=cell(5,1); rows=[];
for j=1:size(configs,1)
    o=opt; o.gridStep=configs(j,1); o.heightStep=configs(j,2); o.zBounds=bounds;
    refinements{j}=q1_02(C,L,A,o); r=refinements{j};
    rows=[rows;repmat(configs(j,:),2,1),r.summary{:,2:4}]; %#ok<AGROW>
    fprintf('完成网格%g m，高程步长%g m\n',configs(j,:));
end
refinement=array2table(rows,VariableNames={'GridStep_m','HeightStep_m','Volume_m3','Mass_t','Nickel_t'});
refinement.Method=repmat(["Trapezoid";"Simpson"],5,1);
writetable(refinement,fullfile(out,'refinement.csv'));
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
writetable(orderTable,fullfile(out,'apparent_orders.csv'));
% RBF和全样本IDW使用完全相同的补全数据、凸包、网格和高程范围。
fprintf('\nRBF / IDW 对比\n');
compareopt=opt; compareopt.gridStep=10; compareopt.heightStep=1;
rbf=q1_02(C,L,A,compareopt); compareopt.method='IDW'; idw=q1_02(C,L,A,compareopt);
shared=[min(rbf.zBounds(1),idw.zBounds(1)),max(rbf.zBounds(2),idw.zBounds(2))];
compareopt.zBounds=shared;
if ~isequal(idw.zBounds,shared), idw=q1_02(C,L,A,compareopt); end
compareopt.method='RBF'; if ~isequal(rbf.zBounds,shared), rbf=q1_02(C,L,A,compareopt); end
comparison=[rbf.summary;idw.summary]; comparison.Interpolator=["RBF";"RBF";"IDW";"IDW"];
writetable(comparison,fullfile(out,'rbf_idw.csv'));
output=struct('cv',cv,'scales',{scales},'sigma',sigma,'N',N,'uncertainty',summary, ...
    'refinement',refinement,'orders',orderTable,'comparison',comparison,'diagnostics',diagnostics);
save(fullfile(out,'q2_results.mat'),'output');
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
