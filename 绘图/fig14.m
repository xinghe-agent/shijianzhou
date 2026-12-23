function fig14
% 图14：幂函数预测区间与验证残差。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
R3.predictions=read_result(fullfile(root,'results','q2_03.csv'),'predictions');
C=[.27 .46 .65;.26 .57 .52;.75 .48 .28;.52 .43 .65];
% 9. 幂函数预测区间和残差。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
T=R3.predictions(R3.predictions.Model=="幂函数",:);n=height(T);ix=(1:n)';
nexttile;fill([ix;flipud(ix)],[T.Lower;flipud(T.Upper)]*1000,[.87 .92 .96],'EdgeColor','none');hold on;plot(ix,T.Q*1000,'ko','MarkerSize',3.5);plot(ix,T.Predicted*1000,'-','Color',C(1,:),'LineWidth',1.3);xlabel('验证测次序号（按时间）');ylabel('流量 / (L/s)');title('(a) 预测流量与95%预测区间');legend('预测区间','观测值','预测值','Location','best','FontSize',8);box off;
nexttile;stem(ix,T.Residual*1000,'Color',C(2,:),'MarkerFaceColor',C(2,:),'MarkerSize',3);hold on;yline(0,'k-');xlabel('验证测次序号（按时间）');ylabel('观测值－预测值 / (L/s)');title('(b) 预测残差');box off;finish(fig,'river_m09_validation');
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
