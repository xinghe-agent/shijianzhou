function river_matlab_verify
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'temp','river_matlab');
a=load(fullfile(out,'q1.mat'));R1=a.R;a=load(fullfile(out,'q2.mat'));R2=a.R;a=load(fullfile(out,'q3.mat'));R3=a.R;
checks=strings(0,1);
T=R1.manual;ix=T.Method~="Trapezoid";assert(max(T.IntegrationError(ix))<1e-10);checks(end+1)="人工断面三种高阶求积与分段二次函数精确积分一致";
assert(max(abs(R1.adcp.Q-R1.adcp.Observed-R1.adcp.Fill))<1e-12);assert(all(isfinite(R1.adcp.Q)));checks(end+1)="ADCP总流量等于观测区与补偿区之和，全部数值有限";
B=R1.benchmark;assert(max(B.Error(B.Case=="Polynomial" & B.Method~="Trapezoid"))<1e-12);
orders=[B.Order(B.Case=="Exponential"&B.Method=="Trapezoid"&B.N==16),B.Order(B.Case=="Exponential"&B.Method=="Simpson"&B.N==16),B.Order(B.Case=="Exponential"&B.Method=="Gauss"&B.N==16)];assert(all(abs(orders-[2 4 6])<.02));checks(end+1)="解析算例核对通过，梯形、辛普森、三点高斯分别接近2、4、6阶";
d=struct('x',[.25;.25;.75;.75],'h',ones(4,1),'a',[0;1;0;1],'v',[2;0;2;0],'B',1);f=RiverNumerics.field(d);q=RiverNumerics.flux(f,'Simpson',8,4);assert(abs(q-.75)<1e-12);checks(end+1)="线性速度梯形断面二维积分与已知流量0.75一致";
for k=1:height(R2.uncertainty)
 t=R2.uncertainty(k,:);x=R2.draws{k};q=RiverNumerics.quantile(x,[.025,.975]);
 assert(max(abs([mean(x),std(x),q(1),q(2)]-[t.Mean,t.Std,t.Lower,t.Upper]))<1e-12);
end
assert(height(R2.design)==30);checks(end+1)="蒙特卡洛样本重算统计一致，完成两类断面与三档预算的五种方案";
for k=1:height(R3.rating)
 t=R3.predictions(R3.predictions.Model==R3.rating.Model(k),:);e=t.Q-t.Predicted;
 assert(abs(sqrt(mean(e.^2))-R3.rating.RMSE(k))<1e-12);
 assert(abs(mean(t.Q>=t.Lower&t.Q<=t.Upper)-R3.rating.Coverage(k))<1e-12);
end
checks(end+1)="预测误差及区间覆盖率与逐测次预测结果一致";
fid=fopen(fullfile(out,'verification.txt'),'w','n','UTF-8');for k=1:numel(checks),fprintf(fid,'PASS %s\n',checks(k));end;fclose(fid);
power=R3.models{2};writetable(table(power.alpha,power.h,power.b,'VariableNames',{'Alpha','H0','Beta'}),fullfile(out,'power_parameters.csv'));
for k=[1 3],m=R3.models{k};disp(R3.rating.Model(k));disp(m.p);disp(m.mu);end
d=R1.hand('ARIK_179');boat=R1.boats('ARIK_131_T02');
metadata=table(R1.hand.Count,R1.boats.Count,numel(d.x),max(d.x),max(d.h),boat.B,max(boat.h),'VariableNames',{'ManualCount','TransectCount','ExamplePointCount','ManualWidth','ManualMaxDepth','ADCPWidth','ADCPMaxDepth'});
writetable(metadata,fullfile(out,'metadata.csv'));disp(metadata);disp(checks);disp('VERIFICATION PASSED');
end
