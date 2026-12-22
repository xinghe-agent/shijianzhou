function R=river_matlab_q2(R1,out)
% 子问题二：蒙特卡洛误差传播与等预算布点比较。
rng(20261223,'twister');N=400;reps=100;
hand=R1.hand('ARIK_179');boat=R1.boats('ARIK_131_T02');
labels=["坐标","水深","流速","联合减半","联合","联合加倍","共享水深偏差","共享流速偏差"];
scales=[.005 0 0 0 0;0 .005 0 0 0;0 0 .01 0 0;.0025 .0025 .005 0 0;.005 .005 .01 0 0;.01 .01 .02 0 0;.005 .005 .01 .005 0;.005 .005 .01 0 .01];
rows={};draws={};
for isboat=0:1
 if isboat,d=boat;id="ARIK_131_T02";else,d=hand;id="ARIK_179";end
 for c=1:numel(labels)
  q=zeros(N,1);
  for k=1:N,q(k)=perturb(d,scales(c,:));end
  interval=RiverNumerics.quantile(q,[.025,.975]);
  rows(end+1,:)={id,labels(c),N,mean(q),std(q),interval(1),interval(2),std(q)/sqrt(N)}; %#ok<AGROW>
  draws{end+1}=q; %#ok<AGROW>
  fprintf('蒙特卡洛 %s %s 完成，均值 %.6f\n',id,labels(c),mean(q));
 end
end
uncertainty=cell2table(rows,'VariableNames',{'ID','Case','N','Mean','Std','Lower','Upper','MCSE'});
RiverNumerics.saveT(out,"uncertainty",uncertainty);
save(fullfile(out,'mc.mat'),'uncertainty','draws','scales');
rows={};locations={};
for realdata=0:1
 if realdata
  d=boat;[xx,ii,kk]=unique(d.x);hh=d.h(ii);counts=accumarray(kk,1);pool=xx(counts>=4);
  B=d.B;left=pool(1);right=pool(end);ff=RiverNumerics.field(d);ref=RiverNumerics.flux(ff,'Simpson',160,32);id="ARIK_131_T02";
 else
  B=1;left=.02;right=.98;ref=1/3;id="解析断面";
 end
 X=linspace(left,right,1001)';
 if realdata,H=interp1(xx,hh,X);else,H=4*X.*(1-X);end
 for M=[24,48,96]
  n=M/4;
  for scheme=["等间距","深水加密","近岸加密","分层随机","自适应"]
   nr=1;if scheme=="分层随机",nr=reps;end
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
    dd=struct('x',blocks(:,1),'h',blocks(:,2),'a',blocks(:,3),'v',blocks(:,4),'B',B);
    estimate=RiverNumerics.flux(RiverNumerics.field(dd),'Simpson',160,32);
    err(r)=abs(estimate/ref-1)*100;
    if r==1 && M==48,locations(end+1,:)={id,scheme,sort(chosen)};end %#ok<AGROW>
   end
   rows(end+1,:)={id,scheme,M,nr,ref,mean(err),std(err),RiverNumerics.quantile(err,.95)}; %#ok<AGROW>
   fprintf('布点 %s %s M=%d 完成\n',id,scheme,M);
  end
 end
end
design=cell2table(rows,'VariableNames',{'Case','Scheme','M','Repeats','Reference','MeanErrorPct','StdErrorPct','P95Pct'});
RiverNumerics.saveT(out,"design",design);
R=struct('uncertainty',uncertainty,'draws',{draws},'design',design,'locations',{locations},'scales',scales);
save(fullfile(out,'q2.mat'),'R');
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
function q=perturb(d,sc)
boat=isfield(d,'a');[X,ii,kk]=unique(d.x);H=d.h(ii);
if boat,B=d.B;else,B=d.x(end);end
Y=X;active=X>0&X<B;
if sc(1)>0
 bad=active;
 while any(bad),Y(bad)=X(bad)+sc(1)*randn(sum(bad),1);bad=active&(Y<=0|Y>=B);end
end
D=H;positive=H>0;bias=sc(4)*randn;
while any(H(positive)+bias<=0),bias=sc(4)*randn;end
if sc(2)>0 || sc(4)>0
 bad=positive;
 while any(bad),D(bad)=H(bad)+bias+sc(2)*randn(sum(bad),1);bad=positive&D<=0;end
end
v=d.v+sc(3)*randn(size(d.v))+sc(5)*randn;
if boat
 dd=struct('x',Y(kk),'h',D(kk),'a',d.a,'v',v,'B',B);q=RiverNumerics.flux(RiverNumerics.field(dd),'Simpson',160,32);
else
 [x,order]=sort(Y);dd=struct('x',x,'h',D(order),'v',v(order));q=RiverNumerics.manual(dd,'Simpson',16);
end
end
