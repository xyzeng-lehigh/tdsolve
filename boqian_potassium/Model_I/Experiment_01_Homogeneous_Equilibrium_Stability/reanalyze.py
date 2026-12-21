"""Independent post-processing of archived solver outputs; no solver execution.
Dependencies: numpy, pandas, matplotlib, scipy. Run python reanalyze.py.
Cell fractions B1,B2 are converted to densities using input theta (=a0).
This mapping reproduces legacy summaries; confirm against exact solver source before final release.
"""
from pathlib import Path
import re, numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'09_Independent_Audit'; OUT.mkdir(exist_ok=True)
FIG=ROOT/'05_Figures'/'Independent'; FIG.mkdir(parents=True,exist_ok=True)
def read(f):
 with f.open() as h:
  next(h); ts=[]; dat=[]; faces=[]; radii=[]
  for line in h:
   if not line.strip():continue
   t,dt,R,n,m=map(float,line.split()); n,m=int(n),int(m)
   a=np.array([np.fromstring(next(h),sep=' ') for _ in range(n)]); b=np.array([float(next(h)) for _ in range(m)])
   assert a.shape==(n,7) and np.isfinite(a).all() and np.isfinite(b).all(); ts.append(t);dat.append(a);faces.append(b);radii.append(R)
 return np.array(ts),np.array(dat),np.array(faces),np.array(radii)
def par(text,key):return float(re.search(r'^\s*'+key+r'\s*=\s*([^\s]+)',text,re.M)[1])
def slope(t,S,lo,hi):
 m=(t>=lo)&(t<=hi)&(S>0);return np.polyfit(t[m],np.log(S[m]),1)[0] if m.sum()>1 else np.nan
def exit_time(t,E,level=.05):
 hits=np.flatnonzero(E>=level)
 if not len(hits):return np.nan
 k=hits[0];return t[k] if k==0 else t[k-1]+(level-E[k-1])*(t[k]-t[k-1])/(E[k]-E[k-1])
rows=[]; series={}; profiles={}
for f in sorted(ROOT.rglob('sol.dat')):
 t,z,faces,R=read(f); inp=f.with_name('input.hcl'); text=inp.read_text(); a=par(text,'theta');u=a*z[:,:,1];i=a*z[:,:,2];P=z[:,:,5];V=z[:,:,6];S=i.max(1)+V.max(1);D=np.maximum.reduce([i.max(1),P.max(1),V.max(1)]);E=np.maximum(D,np.abs(u-a).max(1));r=z[0,:,0];eps=par(text,'init_eps') if 'init_eps' in text else np.nan
 rad=np.loadtxt(f.with_name('rad.dat'));assert rad.ndim==2 and rad.shape[1]==2 and np.isfinite(rad).all(); assert np.all(np.diff(t)>=0) and np.all(np.diff(faces,axis=1)>0)
 params=dict(Nx=int(par(text,'Nx')),dt=par(text,'dt_init'),T_requested=par(text,'Tterm'))
 assert z.shape[1]==params['Nx'] and abs(t[-1]-params['T_requested'])<1e-8
 init_error=np.max(np.abs(V[0]-eps*(1+(1-r*r)**2))) if np.isfinite(eps) else np.nan
 row=dict(path=str(f.parent.relative_to(ROOT)),a0=a,R0=3*a/(1+a),epsilon=eps,**params,T_actual=t[-1],snapshots=len(t),initial_V_error=init_error,other_initial_error=max(np.abs(u[0]-a).max(),i[0].max(),P[0].max()),min_component=min(u.min(),i.min(),P.min(),V.min()),radius_error=max(np.max(np.abs(R-1)),np.max(np.abs(rad[:,1]-1))),cell_fraction_balance_error=np.max(np.abs(z[:,:,1:4].sum(2)-1)),lambda_theory=(-2-a+np.sqrt(a*a+12*a))/2,slope_10_15=slope(t,S,10,15),slope_8_12=slope(t,S,8,12),exit_time=exit_time(t,E),final_S=S[-1],final_D=D[-1],final_E=E[-1],final_u_min=u[-1].min(),final_u_max=u[-1].max(),peak_S=S.max(),max_sampled_E=E.max(),report_present=f.with_name('report').exists())
 rows.append(row)
 if row['path'].startswith(('01_','02_','03_')):series[(a,eps)]=(t,S,D,E);profiles[(a,eps)]=(r,u[-1]);
 if np.isfinite(eps):assert init_error<1e-15 and row['other_initial_error']<1e-12
frame=pd.DataFrame(rows);frame.to_csv(OUT/'All_20_Runs_Independent_Diagnostics.csv',index=False)
primary=frame[frame.path.str.startswith(('01_','02_','03_'))].copy();primary.to_csv(OUT/'Primary_9_Runs_Independent_Diagnostics.csv',index=False)
# compare key legacy quantities with independently parsed outputs
legacy=pd.read_csv(ROOT/'04_Original_Results/Original_Amplitude_Sweep_Summary.csv'); checks=[]
for _,x in legacy.iterrows():
 y=primary[(primary.a0==x.a0)&np.isclose(primary.epsilon,x.epsilon,rtol=1e-10,atol=0)].iloc[0]
 for name in ['final_S','final_E','final_u_min','final_u_max','initial_V_error','other_initial_error','min_component','radius_error']:
  checks.append((x['case'],name,x[name],y[name],abs(x[name]-y[name])))
 if x.a0==.25: checks.append((x['case'],'fit_slope_10_15',x.fit_slope,y.slope_10_15,abs(x.fit_slope-y.slope_10_15)))
 if x.a0==1:checks.append((x['case'],'exit_time',x["exit_time_E_0.05"],y.exit_time,abs(x["exit_time_E_0.05"]-y.exit_time)))
pd.DataFrame(checks,columns=['case','quantity','original','recomputed','absolute_difference']).to_csv(OUT/'Original_vs_Recomputed.csv',index=False)
# resolution sensitivity: preserve original analysis separately, explicitly distinguish sensitivity from convergence order
res=frame[frame.path.str.startswith('06_') | (frame.path.str.startswith(('01_','03_'))&np.isclose(frame.epsilon,1e-4,atol=0))].copy();res.to_csv(OUT/'Resolution_Sensitivity_Recomputed.csv',index=False)
for a,label in [(.25,'Subcritical'),(.5,'Critical'),(1.,'Supercritical')]:
 fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
 for eps in [1e-3,1e-4,1e-5]:
  t,S,D,E=series[a,eps];ax[0].semilogy(t,np.where(D>0,D,np.nan),label=f'epsilon={eps:g}');ax[1].semilogy(t,np.where(E>0,E,np.nan),label=f'epsilon={eps:g}')
 for j,y in enumerate(['Transverse distance D(t)','Distance to initial equilibrium E(t)']):ax[j].set(xlabel='Time',ylabel=y);ax[j].grid(alpha=.2);ax[j].legend(fontsize=8)
 fig.suptitle(f'{label}: R0 = {3*a/(1+a):g} (archived numerical outputs)');fig.savefig(FIG/f'{label}_Transverse_and_Equilibrium_Distances.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,4),layout='constrained');u=primary[primary.a0==1].sort_values('epsilon');x=np.log(1/u.epsilon); y=u.exit_time; m,c=np.polyfit(x,y,1); lam=(np.sqrt(13)-3)/2;ax.plot(x,y,'o',label=f'Recomputed; fit slope={m:.6f}');ax.plot(x,c+m*x,label='Least-squares fit');ax.plot(x,y.mean()+(x-x.mean())/lam,'--',label=f'Theory slope={1/lam:.6f}');ax.set(xlabel='log(1/epsilon)',ylabel='Exit time (E=0.05)');ax.legend(fontsize=8);ax.grid(alpha=.2);fig.savefig(FIG/'Supercritical_Exit_Time_Recomputed.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(7,4),layout='constrained');
for a in [.25,.5,1.]:
 r,u=profiles[a,1e-4];ax.plot(r,u,label=f'R0={3*a/(1+a):g}, terminal profile');ax.axhline(a,ls=':',lw=.8)
ax.set(xlabel='Radius r',ylabel='Healthy-cell density at terminal time');ax.legend(fontsize=8);ax.grid(alpha=.2);fig.savefig(FIG/'Terminal_Healthy_Cell_Profiles_eps_1e-4.png',dpi=180);plt.close(fig)
print('Parsed',len(frame),'runs. Primary comparison max absolute discrepancy:',max(x[-1] for x in checks));print('Exit time slope',m,'theory',1/lam)
# Recompute the continuous radial-mode eigenvalues; retain the original modal fits.
from scipy.special import jn_zeros
mode_rows=[]
for f in sorted((ROOT/'08_Supplementary_Radial_Modes_Experiment_06').rglob('modes.csv')):
 a={'stable':.25,'critical':.5,'unstable':1.}[f.parent.name]
 d=pd.read_csv(f); k=d.k.to_numpy(dtype=int); mu=np.r_[0.,jn_zeros(1,int(k.max()))**2][k]
 z=1+a+.1*mu; lam=(-(1+z)+np.sqrt((1-z)**2+12*a))/2
 for j,(_,x) in enumerate(d.iterrows()):mode_rows.append(dict(case=f.parent.name,k=int(x.k),radial_mu_recomputed=mu[j],original_mu=x.mu_k,lambda_continuous_recomputed=lam[j],original_lambda_continuous=x.lambda_theory,original_lambda_discrete=x.lambda_theory_discrete,original_lambda_measured=x.lambda_measured,measured_minus_continuous=x.lambda_measured-lam[j],measured_minus_original_discrete=x.lambda_measured-x.lambda_theory_discrete))
pd.DataFrame(mode_rows).to_csv(OUT/'Radial_Mode_Theory_Check.csv',index=False)
# Replot all measured rates in both fixed windows, not only the closest fit.
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for j,a in enumerate([.25,1.]):
 d=primary[primary.a0==a].sort_values('epsilon');ax[j].semilogx(d.epsilon,d.slope_8_12,'o-',label='t=8-12');ax[j].semilogx(d.epsilon,d.slope_10_15,'s-',label='t=10-15');ax[j].axhline(d.lambda_theory.iloc[0],ls='--',label='Continuous theory');ax[j].set(xlabel='Perturbation epsilon',ylabel='Fitted slope',title=f'R0={3*a/(1+a):g}');ax[j].grid(alpha=.2);ax[j].legend(fontsize=8)
fig.savefig(FIG/'Rate_Comparison_Both_Fitting_Windows.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(2,2,figsize=(10,6),layout='constrained')
for j,a in enumerate([.25,1.]):
 d=res[res.a0==a]; ss=d[np.isclose(d.dt,.01)].sort_values('Nx'); tt=d[d.Nx==100].sort_values('dt'); col='slope_10_15' if a==.25 else 'slope_8_12';
 for i,(dd,xkey) in enumerate([(ss,'Nx'),(tt,'dt')]):
  ax[j,i].plot(dd[xkey],dd[col],'o-');ax[j,i].set(xlabel=xkey,ylabel='Fitted slope',title=f'R0={3*a/(1+a):g}; '+('fixed dt=0.01' if i==0 else 'fixed Nx=100'));ax[j,i].grid(alpha=.2);ax[j,i].ticklabel_format(axis='y',useOffset=False)
fig.savefig(FIG/'Spatial_and_Temporal_Resolution_Sensitivity.png',dpi=180);plt.close(fig)
