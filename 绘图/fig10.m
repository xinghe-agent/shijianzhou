function fig10
% 图10：人工断面水深与平均流速。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
P=readtable(fullfile(root,'数据集','data2','cross_section_points.csv'),'TextType','string');
t=sortrows(P(P.survey_id=="ARIK_179",:),'distance_m');
d=struct('x',t.distance_m-t.distance_m(1),'h',t.depth_m,'v',t.mean_velocity_mps);
C=[.27 .46 .65;.26 .57 .52];
% 1. 人工断面及平均流速。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;x=linspace(0,d.x(end),400);h=interp1(d.x,d.h,x);fill([x,fliplr(x)],[zeros(size(h)),fliplr(h)],[.9 .94 .97],'EdgeColor','none');hold on;
plot(d.x,d.h,'-o','Color',C(1,:),'MarkerFaceColor',C(1,:),'MarkerSize',3.5);set(gca,'YDir','reverse');xlabel('横向距离 / m');ylabel('水深 / m');title('(a) 断面地形');axis tight;box off;
nexttile;plot(d.x,d.v,'-o','Color',C(2,:),'MarkerFaceColor',C(2,:),'MarkerSize',3.5,'LineWidth',1.2);xlabel('横向距离 / m');ylabel('平均流速 / (m/s)');title('(b) 垂线平均流速');grid on;box off;finish(fig,'river_m01_manual');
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
