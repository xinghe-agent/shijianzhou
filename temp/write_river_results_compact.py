from pathlib import Path
import pandas as pd
p=Path('temp/river_matlab');names={'Trapezoid':'复化梯形','Simpson':'复化辛普森','Gauss':'三点高斯','Spline':'样条积分'}
m=pd.read_csv(p/'manual.csv');a=pd.read_csv(p/'adcp.csv');b=pd.read_csv(p/'benchmark.csv');u=pd.read_csv(p/'uncertainty.csv');d=pd.read_csv(p/'design.csv');r=pd.read_csv(p/'rating.csv')
rows=[]
for key,name in names.items():
 x=m[(m.ID=='ARIK_179')&(m.Method==key)&(m.N==16)].iloc[0];y=a[(a.ID=='ARIK_131_T02')&(a.Method==key)&(a.N==160)].iloc[0];z=b[(b.Case=='Exponential')&(b.Method==key)&(b.N==16)].iloc[0]
 exp=int(f'{z.Error:e}'.split('e')[1]);mant=z.Error/10**exp
 rows.append(f'{name} & {x.Q*1000:.3f} & {y.Q*1000:.3f} & ${mant:.3f}\\times10^{{{exp}}}$ & {z.Order:.3f} '+r'\\')
values={'METHODS':'\n'.join(rows)};rows=[]
for key,name in [('ARIK_179','人工断面'),('ARIK_131_T02','ADCP断面')]:
 x=u[(u.ID==key)&(u.Case=='联合')].iloc[0];rows.append(f'{name} & {x.Mean*1000:.3f} & {x.Std*1000:.3f} & $[{x.Lower*1000:.3f},\\,{x.Upper*1000:.3f}]$ '+r'\\')
values['UNCERTAINTY']='\n'.join(rows);rows=[]
for key in ['等间距','深水加密','近岸加密','分层随机','自适应']:
 vals=[d[(d.Case=='解析断面')&(d.Scheme==key)&(d.M==n)].iloc[0].MeanErrorPct for n in [24,48,96]];vals.append(d[(d.Case=='ARIK_131_T02')&(d.Scheme==key)&(d.M==48)].iloc[0].MeanErrorPct)
 rows.append(key+' & '+' & '.join(f'{v:.2f}' for v in vals)+' '+r'\\')
values['DESIGN']='\n'.join(rows)
values['RATING']='\n'.join(f'{x.Model} & {x.RMSE*1000:.3f} & {x.MAE*1000:.3f} & {x.Bias*1000:.3f} '+r'\\' for _,x in r.iterrows())
s=Path('temp/river_results_compact_template.tex').read_text(encoding='utf-8-sig')
for k,v in values.items():s=s.replace('@'+k+'@',v)
p=Path('论文/实践报告.tex');old=p.read_text(encoding='utf-8');backup=Path('temp/实践报告_河流结果精简前.tex')
if not backup.exists():backup.write_text(old,encoding='utf-8')
marker='% ==================== 河流课题：MATLAB计算结果 ===================='
old=old[:old.index(marker)]
p.write_text(old+s+'\n'+r'\end{document}'+'\n',encoding='utf-8')
Path('temp/river_results_matlab.tex').write_text(s,encoding='utf-8')
