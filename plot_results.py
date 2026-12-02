"""Redraw archived summaries only; no simulation or model fitting."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
(root/'figures').mkdir(exist_ok=True)
p=pd.read_csv(root/'simulation/archived/summary/posterior_errors.csv')
m=pd.read_csv(root/'simulation/archived/summary/metrics.csv')
plt.rcParams.update({'font.family':'DejaVu Serif','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'legend.fontsize':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
sc=[f'S{i:02d}' for i in range(1,13)]
methods=['free','rvb']; labels=['Product VI','RVB']; marks=['s','^']
fig,ax=plt.subplots(2,2,figsize=(6.7,4.6),sharex=True,sharey=True,layout='constrained')
for a,f in zip(ax.flat,['plus','logRR','minus','curv']):
    a.axhline(1,ls='--',lw=.8,c='.35'); a.set_title({'plus':'Level contrast','logRR':'Weighted log ratio','minus':'Single-cell risk','curv':'Curvature contrast'}[f],loc='left',fontweight='bold')
    for j,(meth,lab,marker) in enumerate(zip(methods,labels,marks)):
        q=p[(p.method==meth)&(p.funcional==f)].set_index('scenario').loc[sc]
        a.plot(np.arange(12)+(j-1)*.15,q.sd_ratio,marker=marker,ms=3.5,lw=0, label=lab)
    for x in [3,7,11]:a.axvspan(x-.43,x+.43,color='.92',zorder=-1)
    a.set_ylim(.95,1.03); a.set_xticks(range(12),['−.75','.45','.75','.45*']*3,rotation=45); a.tick_params(labelsize=7)
    for k,n in enumerate([120,300,1200]):
        a.text(1.5+4*k,.9515,f'n={n}',ha='center',va='bottom',fontsize=7)
    for x in [3.5,7.5]: a.axvline(x,c='.7',lw=.6)
fig.supylabel('Mean posterior SD ratio (method / reference)'); fig.supxlabel('Weak truth (asterisk and shading: misspecified)')
handles,lab=ax[0,0].get_legend_handles_labels(); fig.legend(handles,lab,loc='outside upper center',ncol=2,frameon=False)
fig.savefig(root/'figures/A1_figure1.pdf', bbox_inches='tight', pad_inches=0.12); plt.close(fig)
# Curv: coverage and widths, correct/misspecified separated in columns; reference and RVB coincide closely, retain both.
fig,ax=plt.subplots(2,2,figsize=(6.7,4.9),sharex='col',sharey='row',gridspec_kw={'width_ratios':[3,1]},layout='constrained')
ms=['reference','rvb','oracle','profile_grid','M3_basal']; labs=['Reference','RVB','Oracle','Grid','AM']; markers=['o','x','^','s','D']
for col,ids in enumerate([[s for s in sc if s not in ['S04','S08','S12']],['S04','S08','S12']]):
  for j,(meth,lab,marker) in enumerate(zip(ms,labs,markers)):
    q=m[(m.method==meth)&(m.funcional=='curv')].set_index('scenario').loc[ids]
    x=np.arange(len(ids))+(j-2)*.09
    ax[0,col].errorbar(x,q.coverage,yerr=q.coverage_mcse.where(q.coverage_mcse>0,np.nan),fmt=marker,ms=3.5,lw=.75,capsize=1.4,label=lab)
    ax[1,col].errorbar(x,q.finite_width_mean,yerr=q.finite_width_mcse,fmt=marker,ms=3.5,lw=.75,capsize=1.4,label=lab)
  ax[0,col].axhline(.95,ls='--',lw=.8,c='.35'); ax[0,col].set_title('Correct specification' if col==0 else 'Misspecified',loc='left'); ax[0,col].set_ylim(0,1.045)
  ax[1,col].set_xticks(range(len(ids)),[f'{m[m.scenario==sid].iloc[0].b0:g}\n{int(m[m.scenario==sid].iloc[0].n)}' for sid in ids]);ax[1,col].set_xlabel(r'$b_0$ and $n$'); ax[0,col].tick_params(labelsize=8);ax[1,col].tick_params(labelsize=8)
ax[0,0].set_ylabel('Wald / projection coverage'); ax[1,0].set_ylabel(r'Mean width ($\sqrt{n}$ scale)')
handles,lab=ax[0,0].get_legend_handles_labels(); fig.legend(handles,lab,loc='outside upper center',ncol=5,frameon=False)
fig.savefig(root/'figures/A1_figure2.pdf'); plt.close(fig)
# ISIS-2: confirmed check output only; ratios of posterior and local IJ SDs.
d=root/'isis2/archived'; assert (d/'PASS').exists()
z=pd.read_csv(d/'table_all_priors.csv'); fs=['RD_std','logRR_std','RD_70plus','RD_70plus_minus_lt60']; titles=['Standardised RD','Standardised log RR','RD, age 70+','RD contrast, 70+ vs <60']; prs=['narrow','main','wide']
fig,ax=plt.subplots(4,2,figsize=(6.7,7.3),sharex=True,sharey=True,layout='constrained')
for i,(f,title) in enumerate(zip(fs,titles)):
  for j,col in enumerate(['sd_ratio','ij_ratio']):
    a=ax[i,j];a.axhline(1,c='.4',lw=.8,ls='--');a.set_ylim(.76,1.065)
    for method,label,marker,offset in [('free','Product VI','s',-.035),('rvb','RVB','^',.035)]:
      vals=z[(z.functional==f)&(z.method==method)].set_index('prior').loc[prs,col];a.plot(np.arange(3)+offset,vals,marker=marker,ms=4,label=label)
    if i==0:a.set_title(['Posterior SD ratio','Local IJ SD ratio'][j]);
    if j==0:a.set_ylabel(title,fontsize=8)
    a.set_xticks(range(3),['5','10','20'])
fig.supxlabel('Weak prior half-width'); handles,lab=ax[0,0].get_legend_handles_labels();fig.legend(handles,lab,loc='outside upper center',ncol=2,frameon=False)
fig.savefig(root/'figures/A1_figureS1.pdf');plt.close(fig)


from matplotlib.lines import Line2D
f=pd.read_csv(root/'limit/58_A1_limite.csv'); c=pd.read_csv(root/'limit/58_A1_comparacion_finita_limite.csv'); truths=[-.75,.45,.75]
colors=plt.rcParams['axes.prop_cycle'].by_key()['color'][:3]
fig,ax=plt.subplots(2,2,figsize=(10,7.6),layout='constrained')
t=c[(c.funcional=='curv')&(c.delta==0)&c.method.isin(['reference','oracle'])]
for a,m,title in [(ax[0,0],'cv_IJ','(a) Finite and limit IJ dispersion'),(ax[0,1],'coverage','(b) Finite and limit Wald coverage')]:
 for b,col in zip(truths,colors):
  for method,ls,mark in [('reference','-','o'),('oracle','--','s')]:
   q=t[(t.b0==b)&(t.method==method)].sort_values('n'); x=np.arange(3); y=q[m+'_finite'].values
   a.plot(x,y,ls=ls,marker=mark,color=col,lw=1.3,ms=4)
   if m=='coverage': a.errorbar(x,y,yerr=q.coverage_mcse,fmt='none',ecolor=col,alpha=.6,capsize=2,lw=.7)
   a.scatter(3+(truths.index(b)-1)*.095+(-.025 if method=='reference' else .025),q[m+'_limit'].iloc[0],marker=mark,color=col,s=22)
 a.set_xticks(range(4),['120','300','1200','Limit']); a.set_title(title,loc='left'); a.set_ylabel(r'CV of $G$ or $n\widehat V_{IJ}$' if m=='cv_IJ' else 'Coverage probability'); a.grid(axis='y',alpha=.2)
ax[0,1].axhline(.95,color='gray',ls=':',lw=.9)
groups=['original','kappa3','c0','normal_prior']; labels=['Original',r'$\kappa=3$',r'$c=0$','Trunc. normal']
t=f[(f.funcional=='curv')&(f.delta==0)&f.method.isin(['P','Q'])]
for a,m,title in [(ax[1,0],'relative_gap','(c) Limit Poincaré gap'),(ax[1,1],'coverage','(d) Limit Wald coverage')]:
 for i,(b,col) in enumerate(zip(truths,colors)):
  for method,offset,mark in [('P',-.033,'o'),('Q',.033,'x')]:
   q=t[(t.b0==b)&(t.method==method)].set_index('regime').loc[groups]; y=q[m].values*(100 if m=='relative_gap' else 1)
   a.scatter(np.arange(4)+(i-1)*.14+offset,y,marker=mark,color=col,s=25)
 a.set_xticks(range(4),labels); a.set_title(title,loc='left'); a.set_ylabel('Gap / sampling variance (%)' if m=='relative_gap' else 'Coverage probability'); a.grid(axis='y',alpha=.2)
ax[1,1].axhline(.95,color='gray',ls=':',lw=.9)
handles=[Line2D([],[],color=col,marker='o',ls='',label=f'$b_0={b:g}$') for b,col in zip(truths,colors)]
ax[0,0].legend(handles=handles+[Line2D([],[],color='black',marker='o',label='Reference'),Line2D([],[],color='black',marker='s',ls='--',label='Oracle')],fontsize=8,ncol=2,loc='upper right')
ax[1,0].legend(handles=[Line2D([],[],color='black',marker='o',ls='',label='P'),Line2D([],[],color='black',marker='x',ls='',label='Q')],fontsize=8,loc='upper right')
fig.savefig(root/'figures/A1_figure3.pdf'); plt.close(fig)
