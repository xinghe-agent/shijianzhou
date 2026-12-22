function river_matlab_main(stage)
% 在MATLAB中运行 addpath('代码'); river_matlab_main
% stage='q1'/'q2'/'q3'/'plot' 可单独重算，默认'all'。
if nargin<1,stage='all';end
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'temp','river_matlab');
if ~isfolder(out),mkdir(out);end
rng(20261223,'twister');
S=readtable(fullfile(root,'数据集','data2','surveys.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
P=readtable(fullfile(root,'数据集','data2','cross_section_points.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
A=readtable(fullfile(root,'数据集','data2','adcp_cells.csv'),'TextType','string','Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'Encoding','UTF-8');
assert(numel(unique(S.survey_id))==height(S));
assert(all(ismember(P.survey_id,S.survey_id)) && all(ismember(A.survey_id,S.survey_id)));
if ismember(stage,{'all','q1'}),R1=river_matlab_q1(S,P,A,out);else,load(fullfile(out,'q1.mat'),'R');R1=R;end
if ismember(stage,{'all','q2'}),river_matlab_q2(R1,out);end
if ismember(stage,{'all','q3'}),river_matlab_q3(S,out);end
if ismember(stage,{'all','plot'}),river_matlab_plot(root,out);end
if strcmp(stage,'all'),river_matlab_verify;end
fprintf('MATLAB 阶段 %s 完成。结果目录：%s\n',stage,out);
end
