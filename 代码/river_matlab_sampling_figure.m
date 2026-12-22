function river_matlab_sampling_figure(root,out)
% 五种布点方案：上排三个，下排两个居中。
a=load(fullfile(out,'q2.mat'));R2=a.R;
folder=fullfile(root,'绘图','问题二','MATLAB结果图');paper=fullfile(root,'论文','figures');
C=[.27 .46 .65;.26 .57 .52;.75 .48 .28;.52 .43 .65;.52 .56 .59];
schemes=["等间距","深水加密","近岸加密","分层随机","自适应"];
fig=figure('Visible','off','Units','centimeters','Position',[2 2 18 10],'Color','white');
positions=[.065 .635 .235 .275;.395 .635 .235 .275;.725 .635 .235 .275;.230 .155 .235 .275;.560 .155 .235 .275];
for k=1:5
 ax=axes(fig,'Position',positions(k,:),'FontName','Microsoft YaHei','FontSize',9,'LineWidth',.7);
 row=find(cellfun(@(v)isequal(v,"解析断面"),R2.locations(:,1)) & cellfun(@(v)isequal(v,schemes(k)),R2.locations(:,2)),1);
 xs=R2.locations{row,3};hs=4*xs.*(1-xs);x=linspace(0,1,201);
 plot(ax,x,4*x.*(1-x),'k-','LineWidth',.8);hold(ax,'on');
 for j=1:numel(xs)
  plot(ax,[xs(j) xs(j)],[0 hs(j)],':','Color',[.7 .7 .7]);
  scatter(ax,repmat(xs(j),4,1),[.15;.4;.65;.9]*hs(j),12,C(k,:),'filled');
 end
 set(ax,'YDir','reverse','XLim',[0 1],'YLim',[0 1.05],'XTick',[0 .5 1],'YTick',[0 .5 1],'Box','off');
 title(ax,sprintf('(%c) %s',char('a'+k-1),schemes(k)),'FontName','Microsoft YaHei','FontWeight','normal');
 xlabel(ax,'归一化横向位置','FontName','Microsoft YaHei');ylabel(ax,'水深','FontName','Microsoft YaHei');
end
name='river_m07_sampling';drawnow;savefig(fig,fullfile(folder,[name '.fig']));
exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',220);
exportgraphics(fig,fullfile(folder,[name '.pdf']),'ContentType','vector');
copyfile(fullfile(folder,[name '.pdf']),fullfile(paper,[name '.pdf']));close(fig);
end
