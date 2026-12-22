function river_matlab_compact_figures(root,out)
% 精简正文图：有效观测带放大图，以及拟合曲线/验证预测组合图。
a=load(fullfile(out,'q1.mat'));R1=a.R;a=load(fullfile(out,'q3.mat'));R3=a.R;
folder=fullfile(root,'绘图','问题二','MATLAB结果图');paper=fullfile(root,'论文','figures');
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultAxesFontSize',10,'defaultTextFontName','Microsoft YaHei','defaultTextFontSize',10);
C=[.27 .46 .65;.26 .57 .52;.75 .48 .28;.52 .43 .65];
d=R1.boats('ARIK_131_T02');f=RiverNumerics.field(d);
x=linspace(min(d.x),max(d.x),241);z=linspace(min(d.a.*d.h),max(d.a.*d.h),161);[X,Z]=meshgrid(x,z);
h=interp1(f.xx,f.hh,x);lo=interp1(f.xx,f.lo,x);hi=interp1(f.xx,f.hi,x);eta=Z./h;
V=f.F(X,Z);V(eta<lo | eta>hi)=NaN;
fig=figure('Units','centimeters','Position',[2 2 13 6.3],'Color','white');
ax=axes(fig);surf(ax,X,Z,V,'EdgeColor','none');view(ax,2);set(ax,'YDir','reverse');axis(ax,'tight');box(ax,'on');
% 蓝—白—橙发散色带以零为中心，颜色直接表示速度方向与大小。
anchors=[.16 .36 .65;1 1 1;.82 .30 .13];cmap=interp1([0 .5 1],anchors,linspace(0,1,257));colormap(ax,cmap);
limit=ceil(max(abs(V(:)),[],'omitnan')*10)/10;clim(ax,[-limit limit]);
cb=colorbar(ax);cb.Label.String='流速 / (m/s)';xlabel(ax,'横向位置 / m');ylabel(ax,'水深 / m');

finish(fig,'river_m02_field');
function finish(fig,name)
 drawnow;savefig(fig,fullfile(folder,[name '.fig']));exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',220);exportgraphics(fig,fullfile(folder,[name '.pdf']),'ContentType','vector');copyfile(fullfile(folder,[name '.pdf']),fullfile(paper,[name '.pdf']));close(fig);
end
end
