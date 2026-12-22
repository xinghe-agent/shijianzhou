function river_matlab_plot(root,out)
% 统一绘图：低饱和配色、成组子图、清楚单位；保存可编辑fig与矢量PDF。
a=load(fullfile(out,'q1.mat'));R1=a.R;a=load(fullfile(out,'q2.mat'));R2=a.R;a=load(fullfile(out,'q3.mat'));R3=a.R;
folder=fullfile(root,'绘图','问题二','MATLAB结果图');paper=fullfile(root,'论文','figures');
if ~isfolder(folder),mkdir(folder);end
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultAxesFontSize',10,'defaultTextFontName','Microsoft YaHei','defaultTextFontSize',10,'defaultAxesLineWidth',.7);
C=[.27 .46 .65;.26 .57 .52;.75 .48 .28;.52 .43 .65;.52 .56 .59];methods=["Trapezoid","Simpson","Gauss","Spline"];labels=["梯形","辛普森","高斯","样条"];
idlist=["ARIK_179","ARIK_131_T02"]; histtitles=["(a) 人工断面","(b) ADCP断面"];
d=R1.hand('ARIK_179');boat=R1.boats('ARIK_131_T02');f=RiverNumerics.field(boat);
% 1. 人工断面及平均流速。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;x=linspace(0,d.x(end),400);h=interp1(d.x,d.h,x);fill([x,fliplr(x)],[zeros(size(h)),fliplr(h)],[.9 .94 .97],'EdgeColor','none');hold on;
plot(d.x,d.h,'-o','Color',C(1,:),'MarkerFaceColor',C(1,:),'MarkerSize',3.5);set(gca,'YDir','reverse');xlabel('横向距离 / m');ylabel('水深 / m');title('(a) 断面地形');axis tight;box off;
nexttile;plot(d.x,d.v,'-o','Color',C(2,:),'MarkerFaceColor',C(2,:),'MarkerSize',3.5,'LineWidth',1.2);xlabel('横向距离 / m');ylabel('平均流速 / (m/s)');title('(b) 垂线平均流速');grid on;box off;finish(fig,'river_m01_manual');
% 2. 有效观测带流速图由末尾的精简绘图函数生成。
% 3. 实测对照、ADCP网格。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;T=R1.manual(R1.manual.Method=="Simpson" & R1.manual.N==16,:);
scatter(T.Official*1000,T.Q*1000,18,C(1,:),'filled','MarkerFaceAlpha',.6);hold on;lim=max([T.Q;T.Official])*1000;plot([0 lim],[0 lim],'k--');axis equal;xlim([0 lim]);ylim([0 lim]);xlabel('报告流量 / (L/s)');ylabel('计算流量 / (L/s)');title('(a) 169个人工断面对照');box off;
nexttile;hold on;
for k=1:4,T=R1.adcp(R1.adcp.ID=="ARIK_131_T02" & R1.adcp.Method==methods(k),:);plot(T.N,T.Q*1000,'-o','Color',C(k,:),'LineWidth',1.2,'MarkerSize',4);end
set(gca,'XScale','log','XTick',[40 80 160 320]);xlabel('横向子区间数');ylabel('流量 / (L/s)');title('(b) ADCP积分网格加密');legend(labels,'Location','best','FontSize',8);grid on;box off;finish(fig,'river_m03_comparison');
% 4. 解析算例误差与实测阶数。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;hold on;
for k=1:4,T=R1.benchmark(R1.benchmark.Case=="Exponential" & R1.benchmark.Method==methods(k),:);plot(T.N,max(T.Error,1e-16),'-o','Color',C(k,:),'LineWidth',1.2,'MarkerSize',4);end
set(gca,'XScale','log','YScale','log','XTick',[2 4 8 16 32 64]);xlabel('子区间数');ylabel('绝对误差');title('(a) 非多项式算例误差');legend(labels,'Location','southwest','FontSize',8);grid on;box off;
nexttile;hold on;
for k=1:4,T=R1.benchmark(R1.benchmark.Case=="Exponential" & R1.benchmark.Method==methods(k),:);plot(T.N,T.Order,'-o','Color',C(k,:),'LineWidth',1.2,'MarkerSize',4);end
set(gca,'XScale','log','XTick',[4 8 16 32 64]);xlabel('子区间数');ylabel('观测收敛阶');title('(b) 逐次加密的收敛阶');ylim([0 7]);grid on;box off;finish(fig,'river_m04_convergence');
% 5. 蒙特卡洛分布。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for j=1:2
 nexttile;row=find(R2.uncertainty.Case=="联合" & R2.uncertainty.ID==idlist(j)); %#ok<NBRAK>
 q=R2.draws{row}*1000;histogram(q,22,'FaceColor',C(j,:),'EdgeColor','white','FaceAlpha',.85);hold on;
 lims=RiverNumerics.quantile(q,[.025,.975]);xline(mean(q),'k-','LineWidth',1.2);xline(lims(1),'k--');xline(lims(2),'k--');xlabel('流量 / (L/s)');ylabel('模拟次数');title(histtitles(j));box off;
end
finish(fig,'river_m05_uncertainty');
% 6. 误差来源与布点方案。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;names=["坐标","水深","流速","联合"];mat=zeros(4,2);
for j=1:2
 for k=1:4,row=R2.uncertainty(R2.uncertainty.ID==idlist(j)&R2.uncertainty.Case==names(k),:);mat(k,j)=row.Std*1000;end
end
bb=bar(mat);bb(1).FaceColor=C(1,:);bb(2).FaceColor=C(2,:);set(gca,'XTickLabel',names);ylabel('流量标准差 / (L/s)');title('(a) 测量误差来源');legend('人工断面','ADCP断面','Location','northwest','FontSize',8);box off;
nexttile;schemes=["等间距","深水加密","近岸加密","分层随机","自适应"];hold on;
for k=1:5,T=R2.design(R2.design.Case=="解析断面" & R2.design.Scheme==schemes(k),:);plot(T.M,T.MeanErrorPct,'-o','Color',C(k,:),'LineWidth',1.2,'MarkerSize',4);end
xlabel('测速点数');ylabel('相对流量误差 / %');title('(b) 解析断面布点比较');xticks([24 48 96]);legend(schemes,'FontSize',8,'Location','northeast');grid on;box off;finish(fig,'river_m06_design');
% 7. 五种方案，上三下二居中。
river_matlab_sampling_figure(root,out);
% 8. 拟合曲线与验证误差。
fig=newfig(18,8);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;T=R3.data;scatter(T.stage_m(R3.train),T.discharge_m3s(R3.train)*1000,15,[.65 .68 .7],'filled');hold on;scatter(T.stage_m(~R3.train),T.discharge_m3s(~R3.train)*1000,24,'k','o');
handles=gobjects(4,1);
for k=1:4,U=R3.curves(R3.curves.Model==R3.rating.Model(k),:);a=~U.Extrapolation;handles(k)=plot(U.H(a),U.Q(a)*1000,'Color',C(k,:),'LineWidth',1.4);plot(U.H(~a),U.Q(~a)*1000,'--','Color',C(k,:),'LineWidth',1.2);end
xlabel('水位 / m');ylabel('流量 / (L/s)');title('(a) 水位—流量拟合及外推');legend(handles,R3.rating.Model,'Location','northwest','FontSize',8);box off;
nexttile;bb=bar([R3.rating.RMSE,R3.rating.MAE]*1000);bb(1).FaceColor=C(1,:);bb(2).FaceColor=C(2,:);set(gca,'XTickLabel',R3.rating.Model);ylabel('误差 / (L/s)');title('(b) 后期33次测量的验证误差');legend('RMSE','MAE','Location','southwest');box off;finish(fig,'river_m08_rating');
% 9. 幂函数预测区间和残差。
fig=newfig(18,7.5);tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
T=R3.predictions(R3.predictions.Model=="幂函数",:);n=height(T);ix=(1:n)';
nexttile;fill([ix;flipud(ix)],[T.Lower;flipud(T.Upper)]*1000,[.87 .92 .96],'EdgeColor','none');hold on;plot(ix,T.Q*1000,'ko','MarkerSize',3.5);plot(ix,T.Predicted*1000,'-','Color',C(1,:),'LineWidth',1.3);xlabel('验证测次序号（按时间）');ylabel('流量 / (L/s)');title('(a) 预测流量与95%预测区间');legend('预测区间','观测值','预测值','Location','best','FontSize',8);box off;
nexttile;stem(ix,T.Residual*1000,'Color',C(2,:),'MarkerFaceColor',C(2,:),'MarkerSize',3);hold on;yline(0,'k-');xlabel('验证测次序号（按时间）');ylabel('观测值－预测值 / (L/s)');title('(b) 预测残差');box off;finish(fig,'river_m09_validation');
river_matlab_compact_figures(root,out);
close all;
 function finish(fig,name)
  drawnow;savefig(fig,fullfile(folder,[name '.fig']));
  exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',220);
  exportgraphics(fig,fullfile(folder,[name '.pdf']),'ContentType','vector');
  copyfile(fullfile(folder,[name '.pdf']),fullfile(paper,[name '.pdf']));
  close(fig);
 end
end
function fig=newfig(w,h)
fig=figure('Units','centimeters','Position',[2 2 w h],'Color','white');
end
