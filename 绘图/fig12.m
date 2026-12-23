function fig12
% 图12：48个测速点下的五种布点方案。直接运行，只生成这一张图，不修改计算结果。
root=fileparts(fileparts(mfilename('fullpath')));
set(groot,'defaultFigureVisible','off','defaultAxesFontName','Microsoft YaHei','defaultTextFontName','Microsoft YaHei');
rng(20261223,'twister');
rows={};locations={};
for realdata=0
 if realdata
  d=boat;[xx,ii,kk]=unique(d.x);hh=d.h(ii);counts=accumarray(kk,1);pool=xx(counts>=4);
  B=d.B;left=pool(1);right=pool(end);ff=rn_field(d);ref=rn_flux(ff,'Simpson',160,32);id="ARIK_131_T02";
 else
  B=1;left=.02;right=.98;ref=1/3;id="解析断面";
 end
 X=linspace(left,right,1001)';
 if realdata,H=interp1(xx,hh,X);else,H=4*X.*(1-X);end
 for M=48
  n=M/4;
  for scheme=["等间距","深水加密","近岸加密","分层随机","自适应"]
   nr=1;if scheme=="分层随机",nr=1;end
   err=zeros(nr,1);
   for r=1:nr
    chosen=[];blocks=[];rates=[];
    t=linspace(0,1,n)';
    if scheme=="自适应",t=linspace(0,1,max(4,floor(n/2)))';end
    if scheme=="近岸加密",t=(1-cos(pi*t))/2;end
    if scheme=="分层随机",t(2:end-1)=((0:n-3)'+rand(n-2,1))/(n-2);end
    if scheme=="深水加密",cdf=cumsum(H);t=(interp1(cdf/cdf(end),X,t,'linear','extrap')-left)/(right-left);t([1,end])=[0;1];end
    targets=left+t*(right-left);
    for j=1:numel(targets),addpoint(targets(j));end
    while numel(chosen)<n
     [xs,ord]=sort(chosen);score=diff(xs).*(abs(diff(rates(ord)))+1e-8);
     if realdata
      for j=1:numel(score)
       if ~any(pool>xs(j)&pool<xs(j+1)&~ismember(pool,chosen)),score(j)=-1;end
      end
     end
     [~,j]=max(score);addpoint((xs(j)+xs(j+1))/2);
    end
    assert(numel(unique(chosen))*4==M);
    if r==1 && M==48,locations(end+1,:)={id,scheme,sort(chosen)};end %#ok<AGROW>
   end
   fprintf('布点 %s %s M=%d 完成\n',id,scheme,M);
  end
 end
end
R2=struct('locations',{locations});
plot_sampling(R2);
 function addpoint(target)
  if realdata
   distance=abs(pool-target);distance(ismember(pool,chosen))=Inf;[~,j]=min(distance);xp=pool(j);
   available=find(d.x==xp);ix=zeros(4,1);depths=[.15,.4,.65,.9];
   for tindex=1:4
    [~,kindex]=min(abs(d.a(available)-depths(tindex)));ix(tindex)=available(kindex);available(kindex)=[];
   end
   h=d.h(ix(1));av=d.a(ix);v=d.v(ix);
  else
   xp=target;h=4*xp*(1-xp);av=[.15;.4;.65;.9];v=1-av;
  end
  chosen(end+1,1)=xp;rates(end+1,1)=h*mean(v);
  blocks=[blocks;repmat([xp,h],4,1),av,v]; %#ok<AGROW>
 end
end
function plot_sampling(R2)
% 五种布点方案：上排三个，下排两个居中。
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
finish(fig,'');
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
