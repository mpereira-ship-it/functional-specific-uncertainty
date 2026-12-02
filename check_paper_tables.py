"""Verify printed synthetic numbers against archived CSVs at their printed precision."""
from pathlib import Path
from decimal import Decimal
import re, pandas as pd, numpy as np
import sys
root=Path(__file__).resolve().parent
if len(sys.argv)!=2: raise SystemExit("Usage: python check_paper_tables.py /path/to/V4.1-sources")
paper=Path(sys.argv[1])
m=pd.read_csv(root/'simulation/archived/summary/metrics.csv').set_index(['scenario','funcional','method']); p=pd.read_csv(root/'simulation/archived/summary/posterior_errors.csv').set_index(['scenario','funcional','method']); s=(paper/'A1_supplement_v4.1.tex').read_text(); t=(paper/'A1_manuscript_v4.1.tex').read_text(); meth={'Reference':'reference','Fixed VI':'fixed','Product VI':'free','RVB':'rvb','Oracle':'oracle','Grid':'profile_grid','AM':'M3_basal','Cond-Q':'conditional_Q','Cond-P':'conditional_P','Laplace':'laplace_basal'}
fail=[];checks=0

def ck(st,x,key):
 global checks
 if st=='--': return
 checks+=1; a=Decimal(st); tol=float(Decimal(1).scaleb(a.as_tuple().exponent))/2
 if not np.isfinite(x) or abs(float(a)-x)>tol+1e-12: fail.append((key,st,x,tol))
for match in re.finditer(r'\\subsection\*\{(Sampling inference|Posterior fidelity): ([\w-]+)\}(.*?)(?=\\subsection\*|\\begin\{table\}|\\clearpage|\\bibliographystyle)',s,re.S):
 mode,f,body=match.groups(); f={'level':'plus','cell':'minus','log-ratio':'logRR','curvature':'curv'}[f]; cols=['bias','sampling_var','mse','mean_IJ','sd_IJ','ratio_IJ','coverage','coverage_mcse','finite_width_mean'] if mode.startswith('Sampling') else ['N_paired','mean_error','mean_abs_error','mean_abs_error_mcse','sd_error','sd_abs_error','sd_ratio']; df=m if mode.startswith('Sampling') else p
 count=0
 for line in body.splitlines():
  if re.match(r'S\d\d & ',line):
   a=line.split('\\\\')[0].strip().split(' & '); key=(a[0],f,meth[a[1]]); z=df.loc[key];count+=1
   assert len(a[2:])==len(cols),(line,cols)
   for k,val in zip(cols,a[2:]):ck(val,z[k],(key,k))
 assert count>0,(f,mode,count)
 print(f,mode,count,'rows')
for label,cols in [('tab:curvature',['bias','sampling_var','ratio_IJ','mse','coverage','coverage_mcse','finite_width_mean']),('tab:mis',['bias','sampling_sd','ratio_IJ','coverage','coverage_mcse'])]:
 body=(t if label=='tab:curvature' else s).split(r'\label{'+label+'}')[1].split(r'\end{table}')[0]
 for line in body.splitlines():
  if re.match(r'(S\d\d|level|log-ratio|cell|curvature) & ',line):
   a=line.split('\\\\')[0].strip().split(' & '); key=(a[0],'curv',meth[a[1]]) if label=='tab:curvature' else (a[1],{'level':'plus','cell':'minus','log-ratio':'logRR','curvature':'curv'}[a[0]],'reference');z=m.loc[key]
   for k,val in zip(cols,a[2:]):ck(val,z[k],(key,k))
for line in t.split(r'\label{tab:correct}')[1].split(r'\end{table}')[0].splitlines():
 if re.match(r'(level|log-ratio|cell|curvature) & ',line):
  a=line.split('\\\\')[0].strip().split(' & '); z=m.xs(({'level':'plus','cell':'minus','log-ratio':'logRR','curvature':'curv'}[a[0]],'reference'),level=('funcional','method')).query('delta==0');
  for val,x in zip(a[1:],[z.coverage,z.ratio_IJ,z.bias.abs()/z.sampling_sd]):
   for q,v in zip(val.split('--'),[x.min(),x.max()]):ck(q,v,(a[0],'range'))
for line in s.split(r'\label{tab:posterior}')[1].split(r'\end{table}')[0].splitlines():
 if re.match(r'(level|log-ratio|cell|curvature) & ',line):
  a=line.split('\\\\')[0].strip().split(' & ');z=p.xs(({'level':'plus','cell':'minus','log-ratio':'logRR','curvature':'curv'}[a[0]],meth[a[1]]),level=('funcional','method'))
  for val,x in zip(a[2:],[z.mean_abs_error,z.sd_ratio]):
   for q,v in zip(val.split('--'),[x.min(),x.max()]):ck(q,v,(a[0],a[1],'range'))
print('Numeric entries checked:',checks,'mismatches:',len(fail));print(*fail[:25],sep='\n');assert not fail
# New v3 tables, direct checks of reported values against the final archives.
from glob import glob
folder=root/'isis2/archived'
i=pd.read_csv(folder/'table_main.csv').set_index(['functional','method']);d=pd.read_csv(folder/'directional.csv').query('design=="observed" and prior=="main"').set_index('functional')
body=t.split(r'\label{tab:isis2}')[1].split(r'\end{table}')[0]
rows=[line.split('\\\\')[0].strip().split(' & ') for line in body.splitlines() if line.startswith('$')];assert len(rows)==4
for row,key in zip(rows,['RD_std','logRR_std','RD_70plus','RD_70plus_minus_lt60']):
 z=i.loc[(key,'reference')];scale=1 if key=='logRR_std' else 100
 vals=[scale*z['mean'],scale*z.sd_post,scale*z.sd_IJ,d.loc[key,'osc_over_active_sd'],i.loc[(key,'free'),'sd_ratio'],i.loc[(key,'rvb'),'sd_ratio']]
 for a,v in zip(row[1:],vals):ck(a,v,('ISIS2',key))
lim=pd.read_csv(root/'limit/58_A1_limite.csv');assert len(lim)==156 and len(lim[['regime','b0','delta']].drop_duplicates())==13
reg={'Original':'original','$\\kappa=3$':'kappa3','$c=0$':'c0','Normal prior':next(x for x in lim.regime.unique() if x not in ['original','kappa3','c0'])}
body=t.split(r'\label{tab:limit}')[1].split(r'\end{table}')[0]
rows=[line.split('\\\\')[0].strip().split(' & ') for line in body.splitlines() if line.split(' & ')[0] in reg];assert len(rows)==12
for a in rows:
 z=lim[(lim.regime==reg[a[0]])&(lim.b0==float(a[1]))&(lim.delta==0)&(lim.funcional=='curv')&(lim.method=='P')].iloc[0]
 for val,x in zip(a[2:],[z.bias,z.sampling_var,z.mean_IJ,z.cv_IJ*100,z.relative_gap*100,z.coverage]):ck(val,x,('limit',a[0],a[1]))
assert np.allclose(lim.mse,lim.sampling_var+lim.bias**2)
assert np.allclose(lim.ratio_IJ,lim.mean_IJ/lim.sampling_var)
status=pd.read_csv(root/'limit/58_A1_estado_convergencia.csv');assert len(status)==13 and status.passed.all() and (status.n_failed==0).all()
print('Total printed entries checked (synthetic plus new limit and main ISIS-2 tables):',checks,'mismatches:',len(fail));print(*fail[:25],sep='\n');assert not fail
