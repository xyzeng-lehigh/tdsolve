"""Recalculate all diagnostics and figures from archived TDSolve output."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'Analysis'; FIG=ROOT/'Figures'; FIG.mkdir(exist_ok=True)
def par(s,k): return float(re.search(r'(?m)^\s*'+k+r'\s*=\s*(\S+)',s)[1])
def read(f):
    ts=[]; zs=[]; Rs=[]
    with f.open() as h:
        assert 'X_c B1 B2 B3 Inc-Viol P V' in next(h)
        for line in h:
            if not line.strip(): continue
            t,dt,R,n,m=map(float,line.split()); n,m=int(n),int(m)
            a=np.array([np.fromstring(next(h),sep=' ') for _ in range(n)])
            faces=np.array([float(next(h)) for _ in range(m)])
            assert a.shape==(n,7) and m==n+1 and np.isfinite(a).all() and np.isfinite(faces).all()
            assert np.all(np.diff(faces)>0) and np.allclose(a[:,0],(faces[1:]+faces[:-1])/2,rtol=0,atol=1e-12)
            ts.append(t); zs.append(a); Rs.append(R)
    return np.array(ts),np.array(zs),np.array(Rs)
rows=[]; traces={}; profiles={}
for f in sorted(ROOT.rglob('sol.dat')):
    s=f.with_name('input.hcl').read_text(); ell=par(s,'init_ell'); eps=par(s,'init_eps'); nx=int(par(s,'Nx')); dt=par(s,'dt_init')
    for k,val in [('theta',1),('dimension',2),('r_0',1),('grow_neg_virus',4/3),('slope',.5),('threshold',np.log(3)),('enable_delay',0),('dt_min',dt),('dt_max',dt)]: assert np.isclose(par(s,k),val),k
    t,z,R=read(f); rad=np.loadtxt(f.with_name('rad.dat')); r=z[0,:,0]; B1,B2,B3=z[:,:,1],z[:,:,2],z[:,:,3]; P,V=z[:,:,5],z[:,:,6]
    q=1+(1-r*r)**2; A=(1+ell)/(2-ell)*(1+ell-.8*(2*r*r-1)/q); I=eps*A*q/(1+ell)
    ic=max(abs(B1[0]-A).max(),abs(B2[0]-I).max(),abs(B3[0]-(1-A-I)).max(),abs(V[0]-eps*q).max(),abs(P[0]).max())
    balance=abs(B1+B2+B3-1).max(); minimum=min(B1.min(),B2.min(),B3.min(),P.min(),V.min()); radius=max(abs(R-1).max(),abs(rad[:,1]-1).max())
    assert rad.ndim==2 and rad.shape[1]==2 and np.isfinite(rad).all()
    assert ic<1e-12 and balance<1e-10 and minimum>=-1e-12 and radius<1e-12
    assert len(r)==nx and abs(t[0])<1e-10 and abs(t[-1]-par(s,'Tterm'))<1e-8 and np.isfinite(t).all() and np.all(np.diff(t)>=0)
    v=V.max(1); assert np.all(v>0); y=np.log(v/v[0]); path=str(f.parent.relative_to(ROOT))
    row=dict(path=path,ell=ell,epsilon=eps,Nx=nx,dt=dt,T_actual=t[-1],initial_error=ic,balance_error=balance,minimum=minimum,radius_error=radius,virus_ratio=v[-1]/v[0])
    for lo,hi in [(0,5),(5,10),(10,20),(20,30)]:
        mask=(t>=lo-1e-8)&(t<=hi+1e-8); assert mask.sum()>1
        rate=np.polyfit(t[mask],y[mask],1)[0];row[f'rate_{lo}_{hi}']=rate;row[f'error_pct_{lo}_{hi}']=abs(rate-ell)/abs(ell)*100
    rows.append(row)
    if path.startswith(('Stable/','Unstable/')): traces[ell,eps]=(t,y); profiles[ell,eps]=(r,A,B1[-1])
    print('PASS',path)
df=pd.DataFrame(rows); assert len(df)==14
old=pd.read_csv(OUT/'All_14_Runs_Diagnostics.csv').set_index('path').sort_index(); new=df.set_index('path').sort_index(); assert old.index.equals(new.index)
diffs=(old-new).abs().max(); assert diffs.max()<1e-10; diffs.rename('max_absolute_difference').to_csv(OUT/'Diagnostic_Reconciliation.csv')
df.to_csv(OUT/'Independent_14_Runs_Diagnostics.csv',index=False)
print('Max reconciliation difference',diffs.max());print(df[['initial_error','balance_error','radius_error','minimum']].agg(['min','max']))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
fig,axs=plt.subplots(1,2,figsize=(8,3.2),layout='constrained')
for ax,ell in zip(axs,[-.1,.1]):
    for eps in [1e-3,1e-4,1e-5]:
        t,y=traces[ell,eps];ax.plot(t,y,label=f'epsilon={eps:g}')
    ax.plot(t,ell*t,'k--',label='Linear theory');ax.set(title=f'ell = {ell:+g}',xlabel='Time',ylabel='log(max V(t) / max V(0))');ax.legend(fontsize=8);ax.grid(alpha=.2)
fig.savefig(FIG/'Virus_growth_and_decay.png');plt.close(fig)
fig,ax=plt.subplots(figsize=(7,3),layout='constrained');r=np.linspace(0,1,501)
for ell in [-.1,.1]:
 q=1+(1-r*r)**2; A=(1+ell)/(2-ell)*(1+ell-.8*(2*r*r-1)/q);ax.plot(r,A,label=f'ell={ell:+g}')
ax.axhline(.5,color='gray',ls='--',label='Homogeneous threshold');ax.set(xlabel='Radius',ylabel='Healthy cell density',title='Prescribed nonconstant equilibria');ax.legend();ax.grid(alpha=.2);fig.savefig(FIG/'Equilibrium_profiles.png');plt.close(fig)
fig,axs=plt.subplots(1,2,figsize=(8,3.2),layout='constrained')
for ax,ell in zip(axs,[-.1,.1]):
 d=df[(df.ell==ell)&(df.Nx==100)&(df.dt==.01)].sort_values('epsilon');ax.semilogx(d.epsilon,d.error_pct_0_5,'o-');ax.set(title=f'ell={ell:+g}',xlabel='Perturbation epsilon',ylabel='Relative rate error (%)');ax.grid(alpha=.2)
fig.savefig(FIG/'Amplitude_sensitivity.png');plt.close(fig)
fig,axs=plt.subplots(2,2,figsize=(8,5),layout='constrained')
for j,ell in enumerate([-.1,.1]):
 for k,(x,mask) in enumerate([('Nx',df.dt==.01),('dt',df.Nx==100)]):
  d=df[(df.ell==ell)&(df.epsilon==1e-4)&mask].sort_values(x);ax=axs[j,k];ax.plot(d[x],d.rate_0_5,'o-');ax.set(title=f'ell={ell:+g}',xlabel=x,ylabel='Fitted rate');ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.grid(alpha=.2)
fig.savefig(FIG/'Resolution_sensitivity.png');plt.close(fig)
