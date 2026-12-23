function fig06
% 图6：镍金属量的蒙特卡洛模拟结果。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
S=read_result(fullfile(root,'results','q1_02.csv'),'mc_samples');
U=read_result(fullfile(root,'results','q1_02.csv'),'uncertainty');
v=S.Nickel_t/1e4; n=numel(v); assert(n==100);
qt=@(x,p) interp1(1:numel(x),sort(x),1+(numel(x)-1)*p);
q=qt(v,[.025 .975]); mu=mean(v); sd=std(v);
ref=U{U.Quantity=="Nickel_t",{'Mean','Std','Lower95','Upper95'}}/1e4;
assert(max(abs([mu sd q]-ref))<1e-8);
blue=[.12 .38 .61]; orange=[.80 .30 .12];
f=newfig(19,7);tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');a=nexttile;hold(a,'on');
histogram(a,v,'BinEdges',59:.75:69.5,'FaceColor',blue,'FaceAlpha',.78,'EdgeColor','w','LineWidth',.8);
ylim(a,[0 27]); xlim(a,[59 69.5]); xticks(a,60:2:68);
l1=xline(a,mu,'-','Color',orange,'LineWidth',2);
l2=xline(a,q(1),'--','Color',blue,'LineWidth',1.5);
xline(a,q(2),'--','Color',blue,'LineWidth',1.5);
xlabel(a,'镍金属量（万 t）'); ylabel(a,'模拟次数');
legend(a,[l1 l2],{'均值','95%分位区间端点'},'Location','northwest','Box','off','FontSize',9);
text(a,69.1,25.3,sprintf('均值 %.2f\n标准差 %.2f',mu,sd),'HorizontalAlignment','right','VerticalAlignment','top','FontSize',9);
a.YGrid='on';
title(a,'(a) 镍金属量分布');
a=nexttile;hold(a,'on');
ns=(10:n)'; lo=zeros(size(ns)); hi=lo; avg=lo;
for j=1:numel(ns)
    w=v(1:ns(j)); bounds=qt(w,[.025 .975]);
    lo(j)=bounds(1); hi(j)=bounds(2); avg(j)=mean(w);
end
band=fill(a,[ns;flipud(ns)],[lo;flipud(hi)],[.88 .93 .97],'EdgeColor','none');
plot(a,ns,lo,'--','Color',blue,'LineWidth',1.1);
plot(a,ns,hi,'--','Color',blue,'LineWidth',1.1);
meanline=plot(a,ns,avg,'Color',orange,'LineWidth',2);
for k=[25 50 100]
    idx=find(ns==k); scatter(a,k,avg(idx),35,orange,'filled','HandleVisibility','off');
end
xlim(a,[10 112]); ylim(a,[60 69]); xticks(a,[10 25 50 75 100]); yticks(a,60:2:68);
xlabel(a,'累计模拟次数'); ylabel(a,'镍金属量（万 t）'); a.YGrid='on';
legend(a,[meanline band],{'累计均值','95%分位区间'},'Location','northwest','Box','off','FontSize',9);
text(a,102,mu,sprintf('%.2f',mu),'Color',orange,'FontSize',9);
text(a,102,q(1),sprintf('%.2f',q(1)),'Color',blue,'FontSize',9);
text(a,102,q(2),sprintf('%.2f',q(2)),'Color',blue,'FontSize',9);
title(a,'(b) 累计均值与分位区间');finish(f,'');
end
function T=read_result(file,section)
options=detectImportOptions(file,'TextType','string');options=setvartype(options,'string');
S=readtable(file,options);S=S(S.Result==string(section),:);
assert(~isempty(S),'Missing result section: %s',section);
fields=unique(S.Field,'stable');T=table;
for k=1:numel(fields)
    part=S(S.Field==fields(k),:);[~,order]=sort(str2double(part.Row));part=part(order,:);
    if part.Type(1)=="numeric",v=str2double(part.Value);
    elseif part.Type(1)=="logical",v=part.Value=="true"|part.Value=="1";
    else,v=part.Value;end
    T.(char(fields(k)))=v;
end
end

function finish(fig,~)
here=fileparts(mfilename('fullpath'));[~,name]=fileparts(mfilename('fullpath'));
out=fullfile(fileparts(here),'论文','figures');
if ~isfolder(out),mkdir(out);end
exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector');
close(fig);
end
function fig=newfig(w,h)
fig=figure('Visible','off','Units','centimeters','Position',[2 2 w h],'Color','white');
end
