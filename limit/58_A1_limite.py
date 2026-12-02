#!/usr/bin/env python3
"""Deterministic limit experiment, A1 equations 11–17. No random draws."""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[v]='1'
from pathlib import Path
import numpy as np,pandas as pd,scipy,sys,json
from scipy.special import expit,roots_legendre,roots_hermitenorm,ndtr,ndtri
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent
J=np.repeat(np.arange(3),2); S=np.tile([-1,1],3); X=np.c_[np.ones(6),J-1]; p=expit(X@np.array([.25,-.5])); W=np.diag(p*(1-p)/6); A=X.T@W@X; Ai=np.linalg.inv(A); M=np.eye(6)-X@Ai@X.T@W
v,U=np.linalg.eigh(A); As=(U*np.sqrt(v))@U.T
wp=X@np.array([1,.5])/6; wm=X@np.array([1,-.5])/6
LAM=np.array([[-.5,-.5,0,0,.5,.5],[0,1,0,0,0,0],[.25,.25,-.5,-.5,.25,.25],wp/(wp@p)-wm/(wm@p)])
a=LAM@(6*W)@X; a0=a@Ai@X.T; sig=np.einsum('ij,jk,ik->i',a,Ai,a); names=['plus','minus','curv','logRR']; truths=[-.75,.45,.75]; c_orig=[.6,-.4,.8]
CASES=[(g,k,c,pr,b,d) for g,k,c,pr,bs,d in [('original',1,c_orig,'uniform',truths,0),('original',1,c_orig,'uniform',[.45],.035),('kappa3',3,c_orig,'uniform',truths,0),('c0',1,[0,0,0],'uniform',truths,0),('normal_prior',1,c_orig,'trunc_normal_0.5',truths,0)] for b in bs]
def h(b):
 b=np.asarray(b); return np.stack([b,b*b,np.sin(b)],axis=-1)
def hp(b): return np.array([1,2*b,np.cos(b)])
def key(c): return dict(regime=c[0],kappa=c[1],prior=c[3],b0=c[4],delta=c[5])
def geom(case):
 group,k,c,pr,b0,d=case; c=np.array(c); K=k*np.eye(3)[J]*(c[J]+S)[:,None]; MK=M@K; B=K.T@W@MK; Dcoef=As@Ai@X.T@W@K; rc=LAM@(6*W)@MK; lc=LAM@(6*W)@K
 protected=[0,3]+([2] if group=='c0' else []); assert abs(rc[protected]).max()<1e-14; rc[protected]=0
 if group=='c0':
  assert abs(Dcoef).max()<1e-14; Dcoef[:]=0
 dev=np.array([d,-2*d,d])[J]*(1-c[J]*S); q=p+dev; V=np.diag(q*(1-q)/6); assert abs(np.c_[X,K].T@dev).max()<1e-14 and np.all((q>0)&(q<1))
 UZ=Ai@X.T@V@MK; Sz=MK.T@V@MK; cv=a@UZ; av=np.einsum('ij,jk,ik->i',a0,V,a0); beta=np.linalg.solve(Sz,cv.T); cond=av-np.sum(cv*beta.T,axis=1); rho2=k*k*np.sum(c*c)/12
 assert min(np.linalg.eigvalsh(B))>0 and min(np.linalg.eigvalsh(Sz))>0 and min(cond)>0 and rho2<1
 return dict(K=K,MK=MK,B=B,Dcoef=Dcoef,rc=rc,lc=lc,V=V,UZ=UZ,Sz=Sz,av=av,beta=beta,cond=cond,rho2=rho2)
def setup(g,pr,gl):
 b,bw=roots_legendre(gl); bw*=.5
 if pr!='uniform': bw*=np.exp(-.5*(b/.5)**2)
 bw/=bw.sum(); H=h(b); D=H@g['Dcoef'].T; R=H@g['rc'].T; base=np.log(bw)-.5*np.einsum('ij,jk,ik->i',H,g['B'],H); return H,D,R,base,bw
def probs(L):
 q=np.exp(L-L.max(axis=1,keepdims=True)); return q/q.sum(axis=1,keepdims=True)
def cov(P,F,G,EF,EG): return (P@(F[:,:,None]*G[:,None,:]).reshape(len(F),-1)).reshape(len(P),F.shape[1],G.shape[1])-EF[:,:,None]*EG[:,None,:]
def response(z,g,st):
 H,D,R,base,bw=st; lp=z@H.T+base; P=probs(lp); Q=P.copy(); qb=lp-.5*np.sum(D*D,axis=1)
 for it in range(1,400):
  old=Q@D; Q=probs(qb+old@D.T); res=abs(Q@D-old).max()
  if res<2e-14: break
 else: raise RuntimeError('fixed point')
 ans={}
 for t,q in [('P',P),('Q',Q)]:
  EH=q@H; ER=q@R; w=cov(q,H,R,EH,ER)
  if t=='Q':
   ED=q@D; mat=np.eye(2)-cov(q,D,D,ED,ED); eig=np.linalg.eigvalsh(mat).min(); assert eig>1-g['rho2']-1e-11
   w+=cov(q,H,D,EH,ED)@np.linalg.solve(mat,cov(q,D,R,ED,ER))
  ans[t]=(ER,w)
 return ans,res,eig,it,abs(P-Q).max()
def exposure(case,g):
 H,D,R,_,bw=setup(g,case[3],161); rows=[]; b0=case[4]
 for i,f in enumerate(names):
  r=g['rc'][i]; grid=np.linspace(-1,1,1001); deriv=lambda b:r@hp(b); roots=[-1.,1.]
  for lo,hi in zip(grid[:-1],grid[1:]):
   if deriv(lo)*deriv(hi)<0: roots.append(brentq(deriv,lo,hi,xtol=1e-14))
  omega=np.ptp(h(roots)@r)
  rows.append(dict(**key(case),funcional=f,R_b=r[0],R_b2=r[1],R_sin=r[2],l_b=g['lc'][i,0],l_b2=g['lc'][i,1],l_sin=g['lc'][i,2],a_intercept=a[i,0],a_slope=a[i,1],a_norm=np.linalg.norm(a[i]),sigma_P2=sig[i],active_sampling_var=g['av'][i],omega_R=omega,exposure=omega/np.sqrt(sig[i]),weak_information=hp(b0)@g['B']@hp(b0),prior_bias=bw@R[:,i]-h(b0)@r,rho2_bound=g['rho2'],rho_bound=np.sqrt(g['rho2']),rho_grid=np.linalg.norm(h(np.linspace(-1,1,10001))@g['Dcoef'].T,axis=1).max(),min_eig_B=np.linalg.eigvalsh(g['B']).min(),min_eig_Sz=np.linalg.eigvalsh(g['Sz']).min(),cross_cov_norm=np.linalg.norm(g['UZ']),conditional_active_var=g['cond'][i]))
 return rows
def integrate(case,gh,gl):
 g=geom(case); st=setup(g,case[3],gl); b0=case[4]; r0=h(b0)@g['rc'].T; x,w=roots_hermitenorm(gh); w/=np.sqrt(2*np.pi); ii=np.indices((gh,)*3).reshape(3,-1).T; z0=x[ii]@np.linalg.cholesky(g['Sz']).T; wt=np.prod(w[ii],axis=1); wt/=wt.sum(); z=z0+g['B']@h(b0)
 acc={t:[] for t in ['P','Q']}; res=0.; eig=1.; its=0; pq=0.
 for start in range(0,len(z),2048):
  sl=slice(start,start+2048); ans,r,e,it,pqd=response(z[sl],g,st); res=max(res,r); eig=min(eig,e); its=max(its,it); pq=max(pq,pqd)
  for t,(m,wz) in ans.items():
   grad=a0.T[None,:,:]+g['MK'][None,:,:]@wz; G=np.einsum('nri,rs,nsi->ni',grad,g['V'],grad); assert G.min()>0
   mu=z0[sl]@g['beta']+m-r0; s=np.sqrt(g['cond']); hw=ndtri(.975)*np.sqrt(G); cover=ndtr((hw-mu)/s)-ndtr((-hw-mu)/s); we=np.einsum('nri,rs,nsi->ni',wz,g['Sz'],wz); acc[t].append((m,mu,G,cover,we))
 rows=[]
 for t in ['P','Q']:
  m,mu,G,cover,we=[np.concatenate([block[i] for block in acc[t]]) for i in range(5)]; bias=wt@mu; vm=wt@((m-wt@m)**2); cross=wt@((z0@g['beta'])*(m-wt@m)); var=g['cond']+wt@((mu-bias)**2); energy=wt@G; sd=np.sqrt(wt@((G-energy)**2)); gap=energy-var; weakgap=wt@we-vm
  assert abs(var-(g['av']+vm+2*cross)).max()<1e-12 and abs(gap-weakgap).max()<1e-8 and gap.min()>-1e-10
  for i,f in enumerate(names):
   rows.append(dict(**key(case),funcional=f,method=t,gh=gh,gl=gl,bias=bias[i],sampling_var=var[i],mse=var[i]+bias[i]**2,mean_IJ=energy[i],sd_IJ=sd[i],cv_IJ=sd[i]/energy[i],ratio_IJ=energy[i]/var[i],gap=gap[i],relative_gap=gap[i]/var[i],coverage=(wt@cover)[i],weak_var=vm[i],cross_cov=cross[i],weak_energy=(wt@we)[i],active_var=g['av'][i],conditional_active_var=g['cond'][i],max_fp_residual=res,min_I_minus_CovD=eig,max_fp_iterations=its,max_node_probability_PQ_diff=pq))
 for i,f in enumerate(names):
  v=g['av'][i]; rows.append(dict(**key(case),funcional=f,method='oracle',gh=gh,gl=gl,bias=0.,sampling_var=v,mse=v,mean_IJ=v,sd_IJ=0.,cv_IJ=0.,ratio_IJ=1.,gap=0.,relative_gap=0.,coverage=.95,weak_var=0.,cross_cov=0.,weak_energy=0.,active_var=v,conditional_active_var=g['cond'][i]))
 return rows
def derivative_check(case):
 g=geom(case); st=setup(g,case[3],161); z=np.vstack([np.zeros(3),np.diag(np.sqrt(np.diag(g['Sz']))),-np.diag(np.sqrt(np.diag(g['Sz'])))]); ans,*_=response(z,g,st); rows=[]
 for step in [1e-4,5e-5]:
  for k in range(3):
   dz=np.eye(3)[k]*step; plus,*_=response(z+dz,g,st); minus,*_=response(z-dz,g,st)
   for t in ['P','Q']:
    fd=(plus[t][0]-minus[t][0])/(2*step); an=ans[t][1][:,k,:]
    for j in range(7):
     for i,f in enumerate(names): rows.append(dict(**key(case),method=t,funcional=f,point=j,score1=z[j,0],score2=z[j,1],score3=z[j,2],axis=k+1,step=step,analytic=an[j,i],fd=fd[j,i],abs_error=abs(fd[j,i]-an[j,i])))
 return rows
MET=['bias','sampling_var','mse','mean_IJ','sd_IJ','cv_IJ','ratio_IJ','gap','relative_gap','coverage']; IDS=['regime','kappa','prior','b0','delta','funcional','method']
def compare_orders(low,high):
 q=low.merge(high,on=IDS,suffixes=('_low','_high'),validate='one_to_one'); rows=[]
 for _,r in q.iterrows():
  for m in MET:
   v=r[m+'_high']; err=abs(v-r[m+'_low']); tol=1e-5 if m=='bias' else 1e-4 if m in ['coverage','cv_IJ','ratio_IJ','relative_gap'] else max(1e-8,1e-4*abs(v)); rows.append(dict(**{k:r[k] for k in IDS},metric=m,gh_low=r.gh_low,gl_low=r.gl_low,gh_high=r.gh_high,gl_high=r.gl_high,low=r[m+'_low'],high=v,abs_diff=err,tolerance=tol,passed=err<=tol))
 return pd.DataFrame(rows)
def finite_compare(final):
 f=pd.read_csv(ROOT.parent/'simulation'/'archived'/'summary'/'metrics.csv'); f=f[f.method.isin(['reference','fixed','free','rvb','oracle'])].copy(); f['limit_method']=f.method.map(dict(reference='P',rvb='P',fixed='Q',free='Q',oracle='oracle')); f['cv_IJ']=f.sd_IJ/f.mean_IJ; l=final[final.regime=='original'].rename(columns={'method':'limit_method'})[['b0','delta','funcional','limit_method']+MET]; out=f.merge(l,on=['b0','delta','funcional','limit_method'],suffixes=('_finite','_limit'),validate='many_to_one'); assert len(out)==240
 for m in ['bias','sampling_var','mse','mean_IJ','sd_IJ','cv_IJ','ratio_IJ','coverage']:
  out[m+'_difference']=out[m+'_finite']-out[m+'_limit']
  if m+'_mcse' in out: out[m+'_difference_over_mcse']=out[m+'_difference']/out[m+'_mcse'].replace(0,np.nan)
 out.to_csv(ROOT/'58_A1_comparacion_finita_limite.csv',index=False); return out

def main():
 ex=[]; fd=[]; levels=[(15,81),(25,81),(25,161),(35,161)]; allrows={x:[] for x in levels}
 for case in CASES:
  ex+=exposure(case,geom(case)); fd+=derivative_check(case)
  for gh,gl in levels: allrows[(gh,gl)]+=integrate(case,gh,gl)
  print('completed',key(case),flush=True)
 frames={x:pd.DataFrame(v) for x,v in allrows.items()}; final=frames[(35,161)]; conv=pd.concat([compare_orders(frames[lo],frames[hi]) for lo,hi in zip(levels[:-1],levels[1:])],ignore_index=True)
 if not conv[(conv.gh_high==35)&(conv.gl_high==161)].passed.all():
  hi=pd.DataFrame([r for case in CASES for r in integrate(case,45,161)]); conv=pd.concat([conv,compare_orders(final,hi)],ignore_index=True); final=hi; frames[(45,161)]=hi
 final.to_csv(ROOT/'58_A1_limite.csv',index=False); conv.to_csv(ROOT/'58_A1_convergencia.csv',index=False); pd.concat(list(frames.values())).to_csv(ROOT/'58_A1_todos_ordenes.csv',index=False); pd.DataFrame(ex).to_csv(ROOT/'58_A1_exposicion.csv',index=False); df=pd.DataFrame(fd); df.to_csv(ROOT/'58_A1_derivadas.csv',index=False); assert df.abs_error.max()<1e-7
 finite_compare(final); mats=[]
 for case in CASES:
  g=geom(case); mats.append({**key(case),**{k:g[k].tolist() for k in ['K','B','V','UZ','Sz','rc','Dcoef']}})
 (ROOT/'58_A1_geometria.json').write_text(json.dumps(dict(X=X.tolist(),W=W.tolist(),A=A.tolist(),M=M.tolist(),a=a.tolist(),cases=mats),indent=2)); print('FINAL',final.gh.iloc[0],len(final),'max FD',df.abs_error.max(),'failures',len(conv[(conv.gh_high==final.gh.iloc[0])&~conv.passed]),flush=True); print(sys.version,'numpy',np.__version__,'scipy',scipy.__version__,'pandas',pd.__version__)
if __name__=='__main__': main()
