%% 子问题一：LIM + SAP 矿体重建与储量估算（不绘图）
% 运行本文件即可。两个程序文件放在同一目录。
% 尺度采用此前Python试算的候选优选值，本程序不重复交叉验证。
% 缺失品位采用报告最新的线性/最近值/同层均值补全规则。
root = fileparts(fileparts(mfilename('fullpath')));
folder = fullfile(root, '数据集', 'data1');
C = readtable(fullfile(folder,'collar.csv'), TextType='string');
L = readtable(fullfile(folder,'litho.csv'), TextType='string');
A = readtable(fullfile(folder,'assay.csv'), TextType='string');
opt = struct('topScale',90, 'thicknessScale',65, ...
    'attributeScale',[40 40 1.5], 'gridStep',10, 'heightStep',1);
result = q1_02(C,L,A,opt);
disp(result.summary)
fprintf('凸包面积 %.2f m²，补全品位 %d 条，未钻穿孔 %d 个。\n', ...
    result.hullArea,result.missingGrades,result.incompleteHoles);
% 全部运行产物保存至temp，不修改输入表。
out = fullfile(root,'temp');
if ~isfolder(out), mkdir(out); end
writetable(result.summary,fullfile(out,'q1_matlab_results.csv'));
writetable(result.sections,fullfile(out,'q1_matlab_sections.csv'));
save(fullfile(out,'q1_matlab_result.mat'),'result','opt');
