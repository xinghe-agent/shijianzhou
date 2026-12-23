function fig11
% 图11：ADCP 有效观测区域流速分布。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
A=readtable(fullfile(root,'数据集','data2','adcp_cells.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
[d,reason,~]=rn_recover(A(A.transect_id=="ARIK_131_T02",:));assert(~isempty(d),reason);
f=rn_field(d);
x=linspace(min(d.x),max(d.x),241);z=linspace(min(d.a.*d.h),max(d.a.*d.h),161);
[X,Z]=meshgrid(x,z);h=interp1(f.xx,f.hh,x);lo=interp1(f.xx,f.lo,x);hi=interp1(f.xx,f.hi,x);eta=Z./h;
V=f.F(X,Z);V(eta<lo|eta>hi)=NaN;
fig=newfig(13,6.3);ax=axes(fig);surf(ax,X,Z,V,'EdgeColor','none');view(ax,2);
set(ax,'YDir','reverse');axis(ax,'tight');box(ax,'on');
anchors=[.16 .36 .65;1 1 1;.82 .30 .13];colormap(ax,interp1([0 .5 1],anchors,linspace(0,1,257)));
limit=ceil(max(abs(V(:)),[],'omitnan')*10)/10;clim(ax,[-limit limit]);
cb=colorbar(ax);cb.Label.String='流速 / (m/s)';xlabel(ax,'横向位置 / m');ylabel(ax,'水深 / m');
finish(fig,'');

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
