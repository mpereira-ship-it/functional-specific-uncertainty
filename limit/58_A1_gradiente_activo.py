"""Descriptive second-order scale diagnostic at u0, for linear risk contrasts."""
import importlib.util
from pathlib import Path
s=importlib.util.spec_from_file_location('limite',Path(__file__).with_name('58_A1_limite.py')); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
import numpy as np,pandas as pd
rows=[]
for i,f in enumerate(m.names):
 if f=='logRR': continue # nonlinear in cell probabilities, excluded from this simple Hessian check
 H=m.X.T@np.diag(m.LAM[i]*m.p*(1-m.p)*(1-2*m.p))@m.X
 for n in [120,300,1200]:
  rows.append(dict(funcional=f,n=n,a_norm=np.linalg.norm(m.a[i]),H11=H[0,0],H12=H[0,1],H22=H[1,1],relative_gradient_rms=np.sqrt(np.trace(H@m.Ai@H.T)/n)/np.linalg.norm(m.a[i])))
pd.DataFrame(rows).to_csv(m.ROOT/'58_A1_gradiente_activo.csv',index=False)
