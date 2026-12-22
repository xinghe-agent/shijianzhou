function plot_ore_surfaces(out)
% 高斯 RBF 曲面、规则网格和钻孔数据点，无水平截面。
here=fileparts(mfilename('fullpath'));
if nargin==0, out=here; end
if ~isfolder(out), mkdir(out); end
root=fileparts(fileparts(fileparts(here)));
old=path; restore=onCleanup(@()path(old)); addpath(fullfile(root,'代码'));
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



for k=1:2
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
name=fullfile(out,filename);
exportgraphics(f,[name '.png'],'Resolution',220);
exportgraphics(f,[name '.pdf'],'ContentType','image','Resolution',300);
savefig(f,[name '.fig']); close(f);
end
end

function z=rbf(p,v,s,q)
K=@(x)exp(-((x(:,1)-p(:,1)').^2+(x(:,2)-p(:,2)').^2)/s^2);
L=chol(K(p),'lower'); w=L'\(L\(v-mean(v))); z=zeros(size(q,1),1);
for k=1:3000:numel(z)
    id=k:min(k+2999,numel(z)); z(id)=mean(v)+K(q(id,:))*w;
end
end
