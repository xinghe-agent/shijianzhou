function plot_horizontal_3d(out)
% 真实三维坐标下的矿体与水平截面。竖向显示比例放大 6 倍。
here=fileparts(mfilename('fullpath'));
if nargin==0, out=here; end
if ~isfolder(out), mkdir(out); end
root=fileparts(fileparts(fileparts(here)));
old=path; restore=onCleanup(@()path(old)); addpath(fullfile(root,'代码'));
read=@(n)readtable(fullfile(root,'数据集','data1',n),TextType='string');
d=q1_02(read('collar.csv'),read('litho.csv'),read('assay.csv'),struct('prepareOnly',true));
tmp=fullfile(root,'temp');
S=readtable(fullfile(tmp,'q1_matlab_sections.csv'));
R=readtable(fullfile(tmp,'q2','rbf_idw.csv'),TextType='string');
M=readtable(fullfile(tmp,'q2','mc_samples.csv'));
names=["01_顶板高程与厚度","02_矿体水平截面","03_矿体东西向剖面","04_截面积与镍金属量","05_插值方法对比","06_镍金属量模拟分布"];
ink=[.09 .20 .30]; sea=[.015 .47 .48]; clay=[.77 .31 .13];
p=d.xy; ok=d.complete; h=d.thickness;
h(~ok)=max(h(~ok),rbf(p(ok,:),h(ok),65,p(~ok,:)));
assert(max(abs(rbf(p,d.top,90,p)-d.top))<1e-6 && max(abs(rbf(p,h,65,p)-h))<1e-6)
edge=p(convhull(p),:);
[X,Y]=meshgrid(0:3:ceil(max(p(:,1))),0:3:ceil(max(p(:,2))));
in=inpolygon(X,Y,edge(:,1),edge(:,2));
q=[X(in),Y(in)]; T=nan(size(X)); H=T;
T(in)=rbf(p,d.top,90,q); H(in)=max(0,rbf(p,h,65,q));
B=T-H;


levels=[240 274 330]; colors=[.06 .30 .57;.12 .53 .55;.85 .43 .13];
f=figure('Visible','off','Color','w','Position',[60 60 1600 820]);
tiledlayout(f,1,2,'Padding','compact','TileSpacing','compact');
for k=1:2
    a=nexttile; hold(a,'on');
    set(a,'FontName','Microsoft YaHei','FontSize',11,'LineWidth',.8);
    if k==1
        surf(a,X,Y,T,'FaceColor',[.46 .69 .72],'FaceAlpha',.32,'EdgeColor','none');
        surf(a,X,Y,B,'FaceColor',[.24 .44 .55],'FaceAlpha',.26,'EdgeColor','none');
        et=rbf(p,d.top,90,edge); eb=et-max(0,rbf(p,h,65,edge));
        surf(a,[edge(:,1) edge(:,1)]',[edge(:,2) edge(:,2)]',[eb et]',...
            'FaceColor',[.35 .58 .65],'FaceAlpha',.24,'EdgeColor','none');
        title(a,'矿体三维形态与水平截面','FontWeight','bold');
    else
        title(a,'三个高程的三维水平截面','FontWeight','bold');
    end
    handles=gobjects(3,1);
    for j=1:3
        e=levels(j); mask=in & T>=e & B<=e;
        [iy,ix]=find(mask(1:end-1,1:end-1)); ids=sub2ind(size(X),iy,ix);
        faces=[ids ids+size(X,1) ids+size(X,1)+1 ids+1];
        handles(j)=patch(a,'Faces',faces,'Vertices',[X(:) Y(:) e*ones(numel(X),1)],...
            'FaceColor',colors(j,:),'EdgeColor','none');
        plot3(a,edge(:,1),edge(:,2),e*ones(size(edge,1),1),':','Color',[.57 .61 .65],'LineWidth',.8);
    end
    xlabel(a,'相对东坐标（m）'); ylabel(a,'相对北坐标（m）'); zlabel(a,'高程（m）');
    xlim(a,[0 1700]); ylim(a,[0 1500]); zlim(a,[190 410]);
    xticks(a,0:400:1600); yticks(a,0:400:1400); zticks(a,[200 240 274 330 400]);
    view(a,[-38 24]); daspect(a,[1 1 1/6]); grid(a,'on'); box(a,'on');
    a.GridAlpha=.12; a.Projection='orthographic';
    labels=arrayfun(@(z)sprintf('%d m  |  %.2f 万 m²',z,S.Area_m2(S.Elevation_m==z)/1e4),levels,'UniformOutput',false);
    legend(a,handles,labels,'Location','southoutside','Orientation','vertical','Box','off','FontSize',11);
end
sgtitle(f,{'矿体重建与水平截面的空间关系','竖向显示比例放大 6 倍；虚线为钻孔凸包边界'},'FontName','Microsoft YaHei','FontSize',15);
name=fullfile(out,'02_矿体水平截面_三维');
exportgraphics(f,[name '.png'],'Resolution',240);
exportgraphics(f,[name '.pdf'],'ContentType','image','Resolution',300);
savefig(f,[name '.fig']);
close(f);
end

function z=rbf(p,v,s,q)
K=@(x)exp(-((x(:,1)-p(:,1)').^2+(x(:,2)-p(:,2)').^2)/s^2);
L=chol(K(p),'lower'); w=L'\(L\(v-mean(v))); z=zeros(size(q,1),1);
for k=1:3000:numel(z)
    id=k:min(k+2999,numel(z)); z(id)=mean(v)+K(q(id,:))*w;
end
end
