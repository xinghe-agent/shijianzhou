function plot_uncertainty_results()
% 从已有模拟样本重绘，不重新抽样。MATLAB R2024a。
here=fileparts(mfilename('fullpath'));
root=fileparts(fileparts(fileparts(here)));
out=fullfile(root,'论文','figures');
S=readtable(fullfile(root,'temp','q2','mc_samples.csv'));
U=readtable(fullfile(root,'temp','q2','uncertainty.csv'),'TextType','string');
v=S.Nickel_t/1e4; n=numel(v); assert(n==100);
qt=@(x,p) interp1(1:numel(x),sort(x),1+(numel(x)-1)*p);
q=qt(v,[.025 .975]); mu=mean(v); sd=std(v);
ref=U{U.Quantity=="Nickel_t",{'Mean','Std','Lower95','Upper95'}}/1e4;
assert(max(abs([mu sd q]-ref))<1e-8);
blue=[.12 .38 .61]; orange=[.80 .30 .12];
[f,a]=canvas();
histogram(a,v,'BinEdges',59:.75:69.5,'FaceColor',blue,'FaceAlpha',.78,'EdgeColor','w','LineWidth',.8);
ylim(a,[0 27]); xlim(a,[59 69.5]); xticks(a,60:2:68);
l1=xline(a,mu,'-','Color',orange,'LineWidth',2);
l2=xline(a,q(1),'--','Color',blue,'LineWidth',1.5);
xline(a,q(2),'--','Color',blue,'LineWidth',1.5);
xlabel(a,'镍金属量（万 t）'); ylabel(a,'模拟次数');
legend(a,[l1 l2],{'均值','95%分位区间端点'},'Location','northwest','Box','off','FontSize',12);
text(a,69.1,25.3,sprintf('均值 %.2f\n标准差 %.2f',mu,sd),'HorizontalAlignment','right','VerticalAlignment','top','FontSize',12);
a.YGrid='on';
output(f,out,'06a_镍金属量模拟分布');
[f,a]=canvas();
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
legend(a,[meanline band],{'累计均值','95%分位区间'},'Location','northwest','Box','off','FontSize',12);
text(a,102,mu,sprintf('%.2f',mu),'Color',orange,'FontSize',12);
text(a,102,q(1),sprintf('%.2f',q(1)),'Color',blue,'FontSize',12);
text(a,102,q(2),sprintf('%.2f',q(2)),'Color',blue,'FontSize',12);
output(f,out,'06b_模拟次数与区间稳定性');
end
function [f,a]=canvas()
f=figure('Visible','off','Color','w','Position',[40 40 850 570]);
a=axes(f,'Position',[.105 .14 .865 .82]); hold(a,'on');
set(a,'FontName','Microsoft YaHei','FontSize',13,'Box','off','TickDir','out','LineWidth',.8,'GridAlpha',.13);
end
function output(f,out,name)
exportgraphics(f,fullfile(out,[name '.png']),'Resolution',300);
exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector');
savefig(f,fullfile(out,[name '.fig'])); close(f);
end
