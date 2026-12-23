function fig13
% 图13：水位—流量拟合及验证误差。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
R3.data=read_result(fullfile(root,'results','q2_03.csv'),'rating_data');
R3.train=str2double(extractBefore(R3.data.datetime_utc,5))<2023;
R3.curves=read_result(fullfile(root,'results','q2_03.csv'),'curves');
R3.rating=read_result(fullfile(root,'results','q2_03.csv'),'rating');
C=[.27 .46 .65;.26 .57 .52;.75 .48 .28;.52 .43 .65];
% 8. 拟合曲线与验证误差。
fig=newfig(18,8);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;T=R3.data;scatter(T.stage_m(R3.train),T.discharge_m3s(R3.train)*1000,15,[.65 .68 .7],'filled');hold on;scatter(T.stage_m(~R3.train),T.discharge_m3s(~R3.train)*1000,24,'k','o');
handles=gobjects(4,1);
for k=1:4,U=R3.curves(R3.curves.Model==R3.rating.Model(k),:);a=~U.Extrapolation;handles(k)=plot(U.H(a),U.Q(a)*1000,'Color',C(k,:),'LineWidth',1.4);plot(U.H(~a),U.Q(~a)*1000,'--','Color',C(k,:),'LineWidth',1.2);end
xlabel('水位 / m');ylabel('流量 / (L/s)');title('(a) 水位—流量拟合及外推');legend(handles,R3.rating.Model,'Location','northwest','FontSize',8);box off;
nexttile;bb=bar([R3.rating.RMSE,R3.rating.MAE]*1000);bb(1).FaceColor=C(1,:);bb(2).FaceColor=C(2,:);set(gca,'XTickLabel',R3.rating.Model);ylabel('误差 / (L/s)');title('(b) 后期33次测量的验证误差');legend('RMSE','MAE','Location','southwest');box off;finish(fig,'river_m08_rating');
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
