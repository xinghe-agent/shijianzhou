function plot_reserves(out)
% 在本目录调用 plot_reserves，可选参数为输出目录。MATLAB R2024a。
here=fileparts(mfilename('fullpath'));
if nargin==0, out=here; end
if ~isfolder(out), mkdir(out); end
root=fileparts(fileparts(fileparts(here)));
old=path; restore=onCleanup(@()path(old)); addpath(fullfile(root,'代码'));
read=@(n)readtable(fullfile(root,'数据集','data1',n),TextType='string');
d=q1_02(read('collar.csv'),read('litho.csv'),read('assay.csv'),struct('prepareOnly',true));
tmp=fullfile(root,'temp');
S=readtable(fullfile(tmp,'q1_matlab_sections.csv'));
R=readtable(fullfile(tmp,'q2','rbf_idw.csv'),TextType='string');
M=readtable(fullfile(tmp,'q2','mc_samples.csv'));
names=["01_顶板高程与厚度","02_矿体水平截面","03_矿体东西向剖面","04_截面积与镍金属量","05_插值方法对比","06_镍金属量模拟分布"];
ink=[.09 .20 .30]; sea=[.015 .47 .48]; clay=[.77 .31 .13];
p=d.xy; ok=d.complete; h=d.thickness;
h(~ok)=max(h(~ok),rbf(p(ok,:),h(ok),65,p(~ok,:)));
assert(max(abs(rbf(p,d.top,90,p)-d.top))<1e-6 && max(abs(rbf(p,h,65,p)-h))<1e-6)
edge=p(convhull(p),:);
[X,Y]=meshgrid(0:3:ceil(max(p(:,1))),0:3:ceil(max(p(:,2))));
in=inpolygon(X,Y,edge(:,1),edge(:,2));
q=[X(in),Y(in)]; T=nan(size(X)); H=T;
T(in)=rbf(p,d.top,90,q); H(in)=max(0,rbf(p,h,65,q));
B=T-H;

% 两张等比例地图，共享底部符号。颜色为物理量，亮度表现顶板坡向。
blue=[15 77 146]/255; teal=[32 136 140]/255; red=[186 71 47]/255;
slate=[.21 .28 .34]; gray=[.66 .72 .76];
pal=interp1(linspace(0,1,9),[27 39 103;28 101 182;33 174 187;82 194 146;178 213 120;248 227 149;213 160 99;144 89 54;255 249 231]/255,linspace(0,1,256));
f=paper(6);
for j=1:2
    a=ax(f,[.075+.455*(j-1) .208 .395 .71]);
    if j==1
        relief(a,X,Y,T,T,[230 400],pal);
        contour(a,X,Y,T,240:20:400,'LineColor',[.19 .22 .25],'LineWidth',.42);
        title(a,'矿体顶板高程');
    else
        relief(a,X,Y,H,T,[0 45],pal);
        contour(a,X,Y,H,5:5:45,'LineColor',[.19 .22 .25],'LineWidth',.42);
        title(a,'矿体厚度'); a.YAxisLocation='right';
    end
    dot=scatter(a,p(ok,1),p(ok,2),10,[.1 .13 .17],'filled','MarkerEdgeColor','white','LineWidth',.35);
    tri=scatter(a,p(~ok,1),p(~ok,2),49,[1 .28 .08],'^','filled','MarkerEdgeColor','k','LineWidth',.6);
    mapframe(a,edge)
    key=ax(f,[.096+.455*(j-1) .065 .352 .019]);
    if j==1, lim=[230 400]; ticks=[230 270 310 350 400]; else,lim=[0 45];ticks=[0 10 20 30 40 45];end
    imagesc(key,lim,[0 1],1:256); colormap(key,pal);
    set(key,'XLim',lim,'YTick',[],'XTick',ticks,'TickLength',[0 0],'FontSize',10);
    text(key,lim(2)+diff(lim)*.065,.5,'m','FontName','Times New Roman');
    if j==1
        leg=legend(a,[dot tri],{'钻穿孔','未钻穿孔'},'Location','southeast','Box','off','FontName','Microsoft YaHei','FontSize',10);
        leg.ItemTokenSize=[14 12];
    end
end
savefigs(f,out,names(1))

% 用斜投影分离三个水平面；右图按真实平面坐标显示最大截面。
f=paper(6.6);
a=ax(f,[.016 .046 .46 .81]);axis(a,'off');xlim(a,[-120 2090]);ylim(a,[-70 1890]);
annotation(f,'textbox',[.01 .864 .46 .056],'String','不同高程的水平截面','FontName','Microsoft YaHei','FontSize',13,'FontWeight','bold','HorizontalAlignment','center','EdgeColor','none');
levels=[240 274 330]; colors=[blue;teal;[.83 .45 .17]];
for j=1:3
    e=levels(j); c=colors(j,:); offset=(j-1)*610;
    % 斜投影仅用于分层展示，不以层间距表示高程差。
    v=min(T-e,e-B); v(~in)=-.01;
    u=edge(:,1)+edge(:,2)*.25; w=edge(:,2)*.365+offset;
    fill(a,u,w,[.93 .95 .96],'EdgeColor',slate,'LineWidth',.8);
    mask=v>=0;

    % 用网格面片显示各水平面，保留不连通区域与孔洞。
    [iy,ix]=find(mask(1:end-1,1:end-1));
    ids=sub2ind(size(X),iy,ix);
    if ~isempty(ids)
        id=[ids ids+size(X,1) ids+size(X,1)+1 ids+1];
        patch(a,'Faces',id,'Vertices',[X(:)+.25*Y(:),offset+.365*Y(:)],'FaceColor',c,'EdgeColor','none');
    end
    line(a,[80 80 395],[offset+190 offset+390 offset+390],'Color',c,'LineWidth',1);
    text(a,55,offset+465,sprintf('%d m',e),'FontName','Times New Roman','FontWeight','bold','Color',c,'FontSize',15);
    text(a,1450,offset+84,sprintf('%.2f 万 m²',S.Area_m2(S.Elevation_m==e)/1e4),'Color',c,'FontSize',11);
end
a=ax(f,[.512 .14 .405 .775]); a.YAxisLocation='right';
v=min(T-274,274-B); v(~in)=-1;
fill(a,edge(:,1),edge(:,2),[.925 .946 .956],'EdgeColor','none');
contourf(a,X,Y,v,[0 0],'LineColor',ink,'LineWidth',.85);
colormap(a,[teal;teal]);mapframe(a,edge);
hit=d.top>=274 & d.top-h<=274;
scatter(a,p(hit,1),p(hit,2),19,[1 .68 .15],'filled','MarkerEdgeColor',ink,'LineWidth',.55)
title(a,'274 m 处的最大水平截面');
scatter(a,826,135,32,[1 .68 .15],'filled','MarkerEdgeColor',ink);
text(a,876,135,sprintf('截面内钻孔  %d 个',sum(hit)),'FontSize',10,'Color',ink);
savefigs(f,out,names(2))

% 剖面位置与对应的地质剖面共享线色与标号。
f=paper(6);
a=ax(f,[.073 .165 .383 .72]);
relief(a,X,Y,T,T,[230 400],pal*.69+.31);
contour(a,X,Y,T,240:20:400,'LineColor',[.35 .38 .4],'LineWidth',.45);
mapframe(a,edge); title(a,'东西向剖面位置');
north=[1000 400]; letters=['A' 'B']; colors=[blue;red];
for j=1:2
    c=colors(j,:); y=north(j);
    x=(0:ceil(max(p(:,1))))'; x=x(inpolygon(x,x*0+y,edge(:,1),edge(:,2)));
    t=rbf(p,d.top,90,[x x*0+y]); b=t-max(0,rbf(p,h,65,[x x*0+y]));
    plot(a,x([1 end]),[y y],'-o','Color',c,'MarkerFaceColor','w','LineWidth',2,'MarkerSize',5);
    text(a,x(1)+20,y+68,letters(j),'FontWeight','bold','Color',c,'BackgroundColor','w','Margin',1);
    text(a,x(end)-80,y+68,[letters(j) '′'],'FontWeight','bold','Color',c,'BackgroundColor','w','Margin',1);
    g=ax(f,[.542 .60-(j-1)*.445 .427 .30]);
    fill(g,[x;flipud(x)],[t;flipud(b)],.76+.24*c,'EdgeColor','none');
    roof=plot(g,x,t,'Color',c,'LineWidth',1.9);
    floorLine=plot(g,x,b,'--','Color',c,'LineWidth',1.45);
    xlim(g,[0 1650]); ylim(g,[200 400]); g.XTick=0:400:1600;g.YTick=200:50:400;g.YGrid='on';
    ylabel(g,'高程（m）');
    title(g,sprintf('%c—%c′    相对北坐标 %d m',letters(j),letters(j),y),'Color',c);
    if j==1
        legend(g,[roof floorLine],{'顶板','底板'},'Box','off','Location','southwest','Orientation','horizontal','FontName','Microsoft YaHei','FontSize',10);
    else
        xlabel(g,'相对东坐标（m）');
    end
end
savefigs(f,out,names(3))

% 对向高程剖面，避免把不同量纲的曲线画在同一尺度。
f=paper(5.8);
z=S.Elevation_m; val=[S.Area_m2/1e4 S.NickelPerHeight_t_m/1000];
labels={'截面积（万 m²）','单位高程镍金属量（千 t/m）'};
for j=1:2
    a=ax(f,[.045+.485*(j-1) .137 .425 .768]);
    c=colors(j,:); v=val(:,j); [peak,k]=max(v);
    fill(a,[0;v;0],[z(1);z;z(end)],.80+.20*c,'EdgeColor','none');
    plot(a,v,z,'Color',c,'LineWidth',1.8);
    line(a,[0 peak],[z(k) z(k)],'Color',c,'LineStyle','--','LineWidth',1.1);
    scatter(a,peak,z(k),48,c,'filled');
    ylim(a,[190 400]); a.YTick=200:20:400; a.YGrid='on'; a.XGrid='on';a.YTickLabel={};
    if j==1
        a.XDir='reverse'; a.YAxisLocation='right'; xlim(a,[0 26]); a.XTick=0:5:25;
        str=sprintf('%.2f 万 m²',peak);
    else
        xlim(a,[0 6.3]);a.XTick=0:6;str=sprintf('%.2f t/m',peak*1e3);
    end
    text(a,peak*.42,z(k)+14,{sprintf('高程 %d m',z(k)),str},'FontWeight','bold','HorizontalAlignment','center','Color',c,'FontSize',11);
    xlabel(a,labels{j});
end
for ztick=200:20:400
    text(a,-.445,ztick,num2str(ztick),'Clipping','off','HorizontalAlignment','center','FontName','Times New Roman','FontSize',12);
end
annotation(f,'textbox',[.402 .914 .196 .075],'String','高程（m）','FontName','Microsoft YaHei','FontSize',12,'EdgeColor','none','HorizontalAlignment','center');
savefigs(f,out,names(4))

% 分组对比同时展示两种求积方法，以基准归一化。
f=paper(5.4);
keys={'Volume_m3','Mass_t','Nickel_t','MeanGrade_pct'};
r=R{R.Interpolator=="RBF" & R.Method=="Simpson",keys};
w=R{R.Interpolator=="IDW" & R.Method=="Simpson",keys};
trap=R{R.Interpolator=="RBF" & R.Method=="Trapezoid",keys};
change=100*[w./r-1;trap./r-1];
cats={'矿体体积','矿石量','镍金属量','平均品位'};
for j=1:2
    a=ax(f,[.116+.475*(j-1) .15 .354 .695]); c=colors(j,:);
    vals=change(j,:);barh(a,1:4,vals,.52,'FaceColor',.18+.82*c,'EdgeColor','none');
    a.YDir='reverse';a.YTick=1:4;a.YTickLabel=cats;a.XGrid='on';ylim(a,[.5 4.5]);
    if j==1
        xlim(a,[0 9.5]);a.XTick=0:2:8;fmt='+%.2f%%';title(a,'插值方法    RBF → IDW');
    else
        xlim(a,[0 .058]);a.XTick=0:.01:.05;fmt='+%.3f%%';title(a,'积分公式    辛普森 → 梯形');
    end
    for k=1:4
        text(a,vals(k)+max(xlim(a))*.018,k,sprintf(fmt,vals(k)),'Color',c,'FontName','Times New Roman','FontSize',12,'FontWeight','bold');
    end
    xlabel(a,'相对变化（%）');
end
annotation(f,'textbox',[.16 .918 .68 .07],'String','基准为 RBF 插值与复化辛普森积分','FontName','Microsoft YaHei','FontSize',11,'Color',slate,'EdgeColor','none','HorizontalAlignment','center');
disp(change)
savefigs(f,out,names(5))

% 按模拟顺序逐行展示原始样本，右侧比较截取前 N 次的分位区间。
f=paper(5.7);
v=M.Nickel_t/1e4; n=[25 50 numel(v)]; q=zeros(3,2);
for j=1:3
    q(j,:)=interp1(1:n(j),sort(v(1:n(j))),1+(n(j)-1)*[.025 .975]);
end
U=readtable(fullfile(tmp,'q2','uncertainty.csv'),TextType='string');
ref=U{U.Quantity=="Nickel_t",{'Mean','Lower95','Upper95'}}/1e4;
assert(max(abs([mean(v) q(end,:)]-ref))<1e-7)
a=ax(f,[.085 .157 .38 .724]);
fill(a,[.5 100.5 100.5 .5],q(end,[1 1 2 2]),[.88 .94 .97],'EdgeColor','none');
plot(a,1:numel(v),v,'Color',[.63 .76 .82],'LineWidth',.7);
scatter(a,1:numel(v),v,20,blue,'filled','MarkerEdgeColor','w','LineWidth',.45);
avg=cumsum(v)./(1:numel(v))';
plot(a,1:numel(v),avg,'Color',red,'LineWidth',1.9);
for y=q(end,:), yline(a,y,'--','Color',blue);end
ylim(a,[59 69]); xlim(a,[0 101]); xlabel(a,'模拟序号');ylabel(a,'镍金属量（万 t）');title(a,'单次模拟值与累计均值');
plot(a,[4 12],[68.3 68.3],'Color',red,'LineWidth',2);
text(a,14,68.3,'累计均值','Color',red,'FontSize',10,'FontWeight','bold');
fill(a,[4 12 12 4],[59.65 59.65 60.05 60.05],[.88 .94 .97],'EdgeColor',blue);
text(a,14,59.85,'95% 分位区间','Color',blue,'FontSize',10);
g=ax(f,[.565 .157 .4 .724]);g.YDir='reverse';g.YTick=1:3;g.YTickLabel={'25 次','50 次','100 次'};
g.XGrid='on';xlim(g,[60 68]);ylim(g,[.45 3.55]);g.XTick=60:2:68;
title(g,'前 N 次模拟的均值与 95% 分位区间'); xlabel(g,'镍金属量（万 t）');
for j=1:3
    mu=mean(v(1:n(j)));
    plot(g,q(j,:),[j j],'-','Color',blue,'LineWidth',2);
    for endpt=q(j,:),line(g,[endpt endpt],j+[-.065 .065],'Color',blue,'LineWidth',1.6);end
    scatter(g,mu,j,70,red,'filled','MarkerEdgeColor','w');
    text(g,mu,j-.19,sprintf('%.2f',mu),'HorizontalAlignment','center','Color',red,'FontWeight','bold');
    for k=1:2
        text(g,q(j,k),j+.20,sprintf('%.2f',q(j,k)),'Color',blue,'HorizontalAlignment','center');
    end
end
disp(ref);savefigs(f,out,names(6))
sheet=repmat(uint8(223),[3*480 2*880 3]);
for i=1:6
    img=imread(fullfile(out,names(i)+".png"));
    s=min(872/size(img,2),472/size(img,1));
    nr=round(size(img,1)*s); nc=round(size(img,2)*s);
    tile=repmat(uint8(255),[472 872 3]);
    % 先做面积平均，保证缩略图中的细线和文字清晰。
    for k=1:3
        blurred=conv2(single(img(:,:,k)),ones(5,'single')/25,'same');
        tile(floor((472-nr)/2)+(1:nr),floor((872-nc)/2)+(1:nc),k)=uint8(interp2(double(blurred),linspace(3,size(img,2)-2,nc),linspace(3,size(img,1)-2,nr)'));
    end
    sheet(floor((i-1)/2)*480+(1:472),mod(i-1,2)*880+(1:872),:)=tile;
end
imwrite(sheet,fullfile(out,'图件总览.png'));
end
function z=rbf(p,v,s,q)
K=@(x)exp(-((x(:,1)-p(:,1)').^2+(x(:,2)-p(:,2)').^2)/s^2);
L=chol(K(p),'lower'); w=L'\(L\(v-mean(v))); z=zeros(size(q,1),1);
for k=1:3000:numel(z)
    id=k:min(k+2999,numel(z)); z(id)=mean(v)+K(q(id,:))*w;
end
end


function f=paper(h)
f=figure('Visible','off','Color','w','Units','pixels','Position',[20 20 1200 100*h],...
    'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Microsoft YaHei',...
    'DefaultAxesFontSize',12,'DefaultTextFontSize',11,'DefaultTextInterpreter','none',...
    'PaperUnits','inches','PaperSize',[12 h],'PaperPosition',[0 0 12 h]);
end
function a=ax(f,pos)
a=axes(f,'Position',pos,'Box','off','TickDir','out','GridAlpha',.14,'LineWidth',.8,...
    'XColor',[.13 .18 .23],'YColor',[.13 .18 .23],'TitleFontSizeMultiplier',1.1);
hold(a,'on');
end
function relief(a,X,Y,v,T,lim,pal)
mask=isfinite(v);
[dx,dy]=gradient(T,3);
shade=(.84+1.35*(dx-dy))./sqrt(1+5*(dx.^2+dy.^2));
shade(~isfinite(shade))=.84;
id=(v-lim(1))/diff(lim);id(~mask)=0;
rgb=reshape(interp1(linspace(0,1,256),pal,min(1,max(0,id(:)))),[size(v) 3]);
rgb=min(1,rgb.*(.57+.54*shade));
for k=1:3
    channel=rgb(:,:,k);channel(~mask)=1;rgb(:,:,k)=channel;
end
imagesc(a,X(1,:),Y(:,1),rgb);a.YDir='normal';
end
function mapframe(a,e)
plot(a,e(:,1),e(:,2),'Color',[.1 .13 .15],'LineWidth',.8)
axis(a,'equal'); xlim(a,[-40 1650]); ylim(a,[-40 1470]);a.Box='on';
a.XTick=0:400:1600; a.YTick=0:350:1400;
xlabel(a,'相对东坐标（m）');ylabel(a,'相对北坐标（m）');
text(a,125,1300,'N','FontName','Times New Roman','FontWeight','bold','HorizontalAlignment','center');
fill(a,[93 125 157 125],[1100 1240 1100 1130],[.1 .13 .15],'EdgeColor','none');
end
function savefigs(f,out,name)
for a=findall(f,'Type','axes')'
    a.XLabel.FontName='Microsoft YaHei';a.YLabel.FontName='Microsoft YaHei';
    a.Title.FontName='Microsoft YaHei';
    if any(contains(string(a.YTickLabel),["矿","品位","金属","次"])),a.FontName='Microsoft YaHei';a.FontSize=11;end
end
drawnow
print(f,fullfile(out,name+".png"),'-dpng','-r400');
% 默认重绘时更新论文已引用的 PDF，自定义输出目录则保留完整图集。
here=fileparts(mfilename('fullpath'));
paperPDF=fullfile(fileparts(fileparts(fileparts(here))),'论文','figures',name+".pdf");
pdfPath=fullfile(out,name+".pdf");
if strcmp(out,here) && isfile(paperPDF), pdfPath=paperPDF; end
print(f,pdfPath,'-dpdf','-painters','-r300');
close(f); disp(name)
end
