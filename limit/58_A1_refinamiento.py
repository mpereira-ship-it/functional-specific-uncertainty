"""Local GH refinement of the cases failing the last quadrature comparison."""
import importlib.util
from pathlib import Path
s=importlib.util.spec_from_file_location('limite',Path(__file__).with_name('58_A1_limite.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
import pandas as pd
r=m.ROOT
final=pd.read_csv(r/'58_A1_limite.csv'); conv=pd.read_csv(r/'58_A1_convergencia.csv'); allord=pd.read_csv(r/'58_A1_todos_ordenes.csv')
keys=['regime','kappa','prior','b0','delta']
status=[]
for case in m.CASES:
 mask=lambda f: (f[keys]==pd.Series(m.key(case))).all(axis=1)
 old=final[mask(final)].copy(); last=int(old.gh.iloc[0]); check=conv[mask(conv)&(conv.gh_high==last)&(conv.gl_high==int(old.gl.iloc[0]))]
 if check.empty: raise RuntimeError('missing convergence record')
 for order in [65,85,105]:
  if check.passed.all(): break
  if order<=last: continue
  hi=pd.DataFrame(m.integrate(case,order,161)); check=m.compare_orders(old,hi); conv=pd.concat([conv,check],ignore_index=True); allord=pd.concat([allord,hi],ignore_index=True); old=hi; last=order
  print('refined',m.key(case),order,'fails',sum(~check.passed),flush=True)
 final=pd.concat([final[~mask(final)],old],ignore_index=True)
 status.append(dict(**m.key(case),gh=last,gl=161,passed=bool(check.passed.all()),n_failed=int(sum(~check.passed))))
final=final.sort_values(m.IDS); final.to_csv(r/'58_A1_limite.csv',index=False); conv.to_csv(r/'58_A1_convergencia.csv',index=False); allord.to_csv(r/'58_A1_todos_ordenes.csv',index=False); pd.DataFrame(status).to_csv(r/'58_A1_estado_convergencia.csv',index=False); m.finite_compare(final)
print(pd.DataFrame(status).to_string(index=False))
