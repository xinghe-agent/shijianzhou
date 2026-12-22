function R=river_matlab_q1(S,P,A,out)
% 子问题一：线性重构、四种积分、参考算例和网格加密。
methods=["Trapezoid","Simpson","Gauss","Spline"];rows={};audit={};
hand=containers.Map;boats=containers.Map;ids=unique(P.survey_id);
for k=1:numel(ids)
 t=sortrows(P(P.survey_id==ids(k),:),'distance_m');
 d=struct('x',t.distance_m-t.distance_m(1),'h',t.depth_m,'v',t.mean_velocity_mps);
 ok=all(t.basic_valid==1) && all(diff(d.x)>0) && d.h(1)==0 && d.h(end)==0;
 audit(end+1,:)={ids(k),height(t),sum(t.basic_valid==1),string(ok),NaN}; %#ok<AGROW>
 if ~ok,continue;end
 hand(char(ids(k)))=d;official=S.discharge_m3s(S.survey_id==ids(k));
 for method=methods
  for n=[2,4,8,16]
   tt=tic;[q,exact]=RiverNumerics.manual(d,method,n);seconds=toc(tt);
   rows(end+1,:)={ids(k),method,n,q,exact,official,abs(q-exact),q-official,seconds}; %#ok<AGROW>
  end
 end
end
manual=cell2table(rows,'VariableNames',{'ID','Method','N','Q','Exact','Official','IntegrationError','Difference','Seconds'});
RiverNumerics.saveT(out,"manual",manual);fprintf('人工断面完成：%d\n',hand.Count);
rows={};ids=unique(A.transect_id);
for k=1:numel(ids)
 t=A(A.transect_id==ids(k),:);[d,reason,ratio]=RiverNumerics.recover(t);
 nv=0;if ~isempty(d),nv=numel(d.v);end
 audit(end+1,:)={ids(k),height(t),nv,reason,ratio}; %#ok<AGROW>
 if isempty(d),continue;end
 boats(char(ids(k)))=d;f=RiverNumerics.field(d);
 sid=t.survey_id(1);official=S.discharge_m3s(S.survey_id==sid);
 for method=methods
  for n=[40,80,160,320]
   tt=tic;[q,obs]=RiverNumerics.flux(f,method,n,n/5);seconds=toc(tt);
   rows(end+1,:)={ids(k),sid,method,n,n/5,q,obs,q-obs,official,seconds}; %#ok<AGROW>
  end
 end
 fprintf('航次 %s 完成\n',ids(k));
end
adcp=cell2table(rows,'VariableNames',{'ID','Survey','Method','N','M','Q','Observed','Fill','Official','Seconds'});
RiverNumerics.saveT(out,"adcp",adcp);
audit=cell2table(audit,'VariableNames',{'ID','Raw','Valid','Status','AxisRatio'});RiverNumerics.saveT(out,"audit",audit);
rows={};
for kind=["Polynomial","Exponential","Reconstructed"]
 for method=methods
  prev=NaN;
  for n=[2,4,8,16,32,64]
   [x,w]=RiverNumerics.quad(n,method);h=4*x.*(1-x);
   if kind=="Polynomial",truth=1/3;q=(w'*(1-x))*(w'*h);
   elseif kind=="Exponential",truth=2*(3-exp(1));q=(w'*(1-x))*(w'*(h.*exp(x)));
   else
    z=(0:n)'/n;d=struct('x',z,'h',4*z.*(1-z),'v',exp(z)/2);
    truth=2*(3-exp(1));q=RiverNumerics.manual(d,method,4);
   end
   er=abs(q-truth);order=NaN;if min(er,prev)>1e-13 && isfinite(prev),order=log2(prev/er);end
   rows(end+1,:)={kind,method,n,q,truth,er,order};prev=er; %#ok<AGROW>
  end
 end
end
benchmark=cell2table(rows,'VariableNames',{'Case','Method','N','Q','Exact','Error','Order'});
RiverNumerics.saveT(out,"benchmark",benchmark);
R=struct('manual',manual,'adcp',adcp,'audit',audit,'benchmark',benchmark,'hand',hand,'boats',boats);
save(fullfile(out,'q1.mat'),'R');
end
