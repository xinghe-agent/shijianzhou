function R=river_matlab_q3(S,out)
% 子问题三：按时间验证四类水位—流量模型，块自助法构造预测区间。
rng(157,'twister');B=500;L=8;
S=sortrows(S,'datetime_utc');
issue=S.sampling_issue;issue(ismissing(issue))="";
ok=S.has_stage_discharge==1 & S.discharge_m3s>=0 & issue~="location dry" & S.gauge_id=="ARIK.AOS.gauge" & S.measurement_location=="ARIK.AOS.discharge";
T=S(ok,:);year=str2double(extractBefore(T.datetime_utc,5));train=year<2023;
x=T.stage_m(train);y=T.discharge_m3s(train);z=T.stage_m(~train);observed=T.discharge_m3s(~train);n=numel(x);
grid=linspace(min(x),max(x),201)';ext=linspace(max(x),max(x)+.2,51)';zz=[z;grid];
ix=zeros(n,B);
for k=1:B
 starts=randi(n-L+1,ceil(n/L),1);a=starts+(0:L-1);a=reshape(a',[],1);ix(:,k)=a(1:n);
end
[~,near]=sort(abs(zz-x'),2);near=near(:,1:min(25,n));
rows={};tune={};predrows={};curverows={};models=cell(4,1);
names=["线性","幂函数","多项式","平滑样条"];
candidates={1,0,[2 3],[.00001 .0001 .001 .01 .1 1]};
for k=1:4
 options=candidates{k};scores=zeros(size(options));
 for ci=1:numel(options)
  err=[];edges=round(linspace(floor(n/2)+1,n+1,5));
  for j=1:4
   v=edges(j):edges(j+1)-1;f=fitmodel(x(1:v(1)-1),y(1:v(1)-1),k,options(ci));
   err=[err;predict(f,x(v))-y(v)]; %#ok<AGROW>
  end
  scores(ci)=sqrt(mean(err.^2));tune(end+1,:)={names(k),options(ci),scores(ci)}; %#ok<AGROW>
 end
 [~,best]=min(scores);param=options(best);f=fitmodel(x,y,k,param);models{k}=f;
 pred=predict(f,z);res=y-predict(f,x);samples=zeros(numel(zz),B);
 for b=1:B
  ff=fitmodel(x(ix(:,b)),y(ix(:,b)),k,param);
  sampleindex=near(sub2ind(size(near),(1:numel(zz))',randi(size(near,2),numel(zz),1)));
  samples(:,b)=predict(ff,zz)+res(sampleindex);
 end
 q=RiverNumerics.quantile(samples',[.025,.975]);lo=q(1,:)';hi=q(2,:)';nv=numel(z);
 e=observed-pred;covered=observed>=lo(1:nv)&observed<=hi(1:nv);
 rows(end+1,:)={names(k),param,n,nv,sqrt(mean(e.^2)),mean(abs(e)),mean(e),mean(covered),min(x),max(x)}; %#ok<AGROW>
 test=T(~train,:);
 for j=1:nv,predrows(end+1,:)={names(k),test.survey_id(j),test.datetime_utc(j),z(j),observed(j),pred(j),e(j),lo(j),hi(j),covered(j)};end %#ok<AGROW>
 yy=predict(f,[grid;ext]);
 for j=1:numel(yy)
  if j<=numel(grid),lower=lo(nv+j);upper=hi(nv+j);else,lower=NaN;upper=NaN;end
  hh=[grid;ext];curverows(end+1,:)={names(k),hh(j),yy(j),lower,upper,j>numel(grid)}; %#ok<AGROW>
 end
 fprintf('水位拟合 %s: RMSE %.4f L/s, 参数 %.6g\n',names(k),sqrt(mean(e.^2))*1000,param);
end
rating=cell2table(rows,'VariableNames',{'Model','Parameter','TrainN','TestN','RMSE','MAE','Bias','Coverage','Hmin','Hmax'});
rolling=cell2table(tune,'VariableNames',{'Model','Parameter','RMSE'});
predictions=cell2table(predrows,'VariableNames',{'Model','ID','Date','H','Q','Predicted','Residual','Lower','Upper','Covered'});
curves=cell2table(curverows,'VariableNames',{'Model','H','Q','Lower','Upper','Extrapolation'});
RiverNumerics.saveT(out,"rating",rating);RiverNumerics.saveT(out,"rolling",rolling);RiverNumerics.saveT(out,"predictions",predictions);RiverNumerics.saveT(out,"curves",curves);
RiverNumerics.saveT(out,"rating_data",T);
R=struct('rating',rating,'rolling',rolling,'predictions',predictions,'curves',curves,'models',{models},'data',T,'train',train);
save(fullfile(out,'q3.mat'),'R');
end
function f=fitmodel(x,y,kind,param)
f=struct('kind',kind);
switch kind
 case {1,3}
  [f.p,~,f.mu]=polyfit(x,y,param);
 case 2
  upper=min(0,min(x)-.001);
  h=fminbnd(@(h)inner(h,x,y),-1,upper,optimset('TolX',1e-7,'Display','off'));
  b=fminbnd(@(b)loss(h,b,x,y),.05,6,optimset('TolX',1e-7,'Display','off'));
  [~,alpha]=loss(h,b,x,y);f.h=h;f.b=b;f.alpha=alpha;
 case 4
  [xx,~,ix]=unique(x);weight=accumarray(ix,1);yy=accumarray(ix,y)./weight;
  f.pp=csaps(xx,yy,1/(1+param),[],weight);
end
end
function val=inner(h,x,y)
[~,val]=fminbnd(@(b)loss(h,b,x,y),.05,6,optimset('TolX',1e-7,'Display','off'));
end
function [val,alpha]=loss(h,b,x,y)
w=(x-h).^b;alpha=max(1e-12,(w'*y)/(w'*w));val=sum((y-alpha*w).^2);
end
function y=predict(f,x)
switch f.kind
 case {1,3},y=polyval(f.p,x,[],f.mu);
 case 2,y=f.alpha*max(x-f.h,0).^f.b;
 case 4,y=fnval(f.pp,x)';y=y(:);
end
end
