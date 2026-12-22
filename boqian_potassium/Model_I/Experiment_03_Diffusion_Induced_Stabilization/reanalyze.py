"""Audit archived output, reconcile original diagnostics, and regenerate figures."""
from pathlib import Path
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'Analysis'; FIG=ROOT/'Figures'
WINDOWS=[(0,5),(5,20),(20,40),(40,60),(60,100)]

def par(s,k):return float(re.search(r'(?m)^\s*'+k+r'\s*=\s*(\S+)',s)[1])
def block(s,k):return re.search(r'(?ms)^[ \t]*'+k+r'[ \t]*\n(.*?)^[ \t]*end[ \t]*$',s)[1]
def read(f):
    ts=[]; zs=[]; Rs=[]; dts=[]
    with f.open() as h:
        assert 'X_c B1 B2 B3 Inc-Viol P V' in next(h)
        for line in h:
            if not line.strip():continue
            t,dt,R,n,m=map(float,line.split()); n,m=int(n),int(m)
            a=np.array([np.fromstring(next(h),sep=' ') for _ in range(n)])
            faces=np.array([float(next(h)) for _ in range(m)])
            assert a.shape==(n,7) and m==n+1 and np.isfinite(a).all() and np.isfinite(faces).all()
            assert np.all(np.diff(faces)>0) and np.allclose(a[:,0],(faces[:-1]+faces[1:])/2,rtol=0,atol=1e-12)
            assert abs(faces[0])<1e-12 and abs(faces[-1]-1)<1e-12
            ts.append(t); zs.append(a); Rs.append(R); dts.append(dt)
    return np.array(ts),np.array(zs),np.array(Rs),np.array(dts)

def main():
    eig=pd.read_csv(OUT/'Independent_Eigenvalues.csv'); rows=[]; traces={}; initial={}; configs=set(); extra=[]
    for inp in sorted(ROOT.rglob('input.hcl')):
        s=inp.read_text(); f=inp.with_name('sol.dat'); eps=par(s,'init_eps'); nx=int(par(s,'Nx')); dt=par(s,'dt_init'); d=par(block(s,'V'),'diffusion')
        for k,val in [('prob_id',3),('framework',3),('theta',1),('dimension',2),('r_0',1),('init_ell',0),('Tinit',0),('Tterm',100),('dt_min',dt),('dt_max',dt),('dt_growth',1),('time_method',0),('newton_tol',1e-14),('Tfreq',.25)]:assert np.isclose(par(s,k),val,rtol=1e-12,atol=0),k
        for b,params in [('global',{'enable_delay':0}),('B1',{'grow_neg_virus':4/3,'grow_block':1}),('B2',{'grow_neg':1,'grow_block':0}),('P',{'grow_neg':1,'diffusion':.1,'slope':.5,'threshold':np.log(3),'burst':1}),('V',{'grow_neg':1,'burst':4,'burst_block':1})]:
            for k,val in params.items():assert np.isclose(par(block(s,b),k),val,rtol=1e-12,atol=0),(b,k)
        assert 'ie_ratio' not in s
        t,z,R,dts=read(f); rad=np.loadtxt(f.with_name('rad.dat')); r=z[0,:,0]; B1,B2,B3=z[:,:,1],z[:,:,2],z[:,:,3]; P,V=z[:,:,5],z[:,:,6]
        q=1+(1-r*r)**2; A=.5*(1-.8*(2*r*r-1)/q); I=eps*A*q
        ic=max(abs(B1[0]-A).max(),abs(B2[0]-I).max(),abs(B3[0]-(1-A-I)).max(),abs(V[0]-eps*q).max(),abs(P[0]).max())
        balance=abs(B1+B2+B3-1).max(); minimum=min(B1.min(),B2.min(),B3.min(),P.min(),V.min())
        assert rad.ndim==2 and rad.shape[1]==2 and np.isfinite(rad).all(); radius=max(abs(R-1).max(),abs(rad[:,1]-1).max())
        assert ic<1e-12 and balance<1e-10 and minimum>=-1e-12 and radius<1e-12
        assert len(r)==nx and abs(t[0])<1e-10 and abs(t[-1]-100)<1e-8 and np.isfinite(t).all() and np.all(np.diff(t)>=0)
        assert np.isfinite(dts).all() and np.all(dts>=0) and np.all(dts<=dt+1e-8)
        assert np.allclose(r,(np.arange(nx)+.5)/nx,rtol=0,atol=1e-12) and np.allclose(z[:,:,0],r,rtol=0,atol=1e-12)
        assert np.all(np.diff(rad[:,0])>=0) and abs(rad[-1,0]-100)<1e-8
        key=(nx,eps)
        if key in initial:assert np.array_equal(initial[key],z[0])
        else:initial[key]=z[0].copy()
        config=(d,eps,nx,dt); assert config not in configs; configs.add(config)
        lam=eig.loc[(eig.Nx==nx)&np.isclose(eig.d3,d),'temporal_eigenvalue'].iloc[0]
        v=V.max(1); assert np.all(v>0); y=np.log(v/v[0]); path=str(inp.parent.relative_to(ROOT))
        row=dict(path=path,d3=d,epsilon=eps,Nx=nx,dt=dt,T_actual=t[-1],initial_error=ic,balance_error=balance,minimum=minimum,radius_error=radius,lambda_discrete=lam,virus_ratio=v[-1]/v[0])
        for lo,hi in WINDOWS:
            m=(t>=lo-1e-8)&(t<=hi+1e-8); assert m.sum()>1; rate=np.polyfit(t[m],y[m],1)[0]; row[f'rate_{lo}_{hi}']=rate;row[f'abs_error_{lo}_{hi}']=abs(rate-lam)
        rows.append(row); extra.append(dict(path=path,peak_ratio=v.max()/v[0],peak_time=t[v.argmax()],max_B1_increase=max(0,np.diff(B1,axis=0).max()),terminal_B1_depletion=abs(B1[-1]-A).max(),peak_P=P.max(),snapshots=len(t)))
        if nx==100 and dt==.01:traces[d,eps]=(t,y)
        assert inp.with_name('report').is_file(); print('PASS',path,flush=True)
    expected={(d,e,100,.01) for d in (.05,.1,.2) for e in (1e-3,1e-4,1e-5)}|{(d,1e-4,n,.01) for d in (.05,.1,.2) for n in (200,400)}|{(d,1e-4,100,dt) for d in (.05,.1,.2) for dt in (.005,.0025)}
    assert configs==expected
    df=pd.DataFrame(rows); new=df.set_index('path').sort_index(); old=pd.read_csv(OUT/'All_21_Runs_Diagnostics.csv').set_index('path').sort_index(); assert new.index.equals(old.index)
    diff=(old-new).abs().max(); assert diff.max()<1e-10; diff.rename('max_absolute_difference').to_csv(OUT/'Diagnostic_Reconciliation.csv')
    base=pd.read_csv(OUT/'Baseline_Diagnostics.csv').set_index('d3').sort_index(); b=df[(df.epsilon==1e-4)&(df.Nx==100)&(df.dt==.01)].drop(columns='path').set_index('d3').sort_index(); assert base.index.equals(b.index); bd=(base-b).abs().max();assert bd.max()<1e-10; bd.rename('max_absolute_difference').to_csv(OUT/'Baseline_Reconciliation.csv')
    df.to_csv(OUT/'Independent_21_Runs_Diagnostics.csv',index=False);pd.DataFrame(extra).to_csv(OUT/'Additional_Diagnostics.csv',index=False)
    print('Maximum diagnostic difference:',diff.max(),'Baseline:',bd.max()); print(df[['initial_error','balance_error','radius_error','minimum']].agg(['min','max']))
    FIG.mkdir(exist_ok=True);plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
    fig,ax=plt.subplots(figsize=(7,3),layout='constrained');r=np.linspace(0,1,501);q=1+(1-r*r)**2;ax.plot(r,.5*(1-.8*(2*r*r-1)/q),label='Fixed healthy-cell profile');ax.axhline(.5,ls='--',color='gray',label='Homogeneous threshold');ax.set(xlabel='Radius r',ylabel='Healthy-cell density',title='Common equilibrium profile');ax.legend();ax.grid(alpha=.2);fig.savefig(FIG/'Equilibrium_profile.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,3),layout='constrained'); e=eig[eig.Nx==800];ax.plot(e.d3,e.threshold_eigenvalue,'o-',label='Threshold eigenvalue');ax.plot(e.d3,e.temporal_eigenvalue,'s-',label='Temporal eigenvalue');ax.axhline(0,color='gray',ls='--');ax.set(xlabel='Virus diffusion d3',ylabel='Eigenvalue',title='Diffusion-induced stabilization');ax.legend();ax.grid(alpha=.2);fig.savefig(FIG/'Diffusion_eigenvalues.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,3),layout='constrained');e=eig[eig.d3==.1];ax.loglog(e.Nx,e.threshold_eigenvalue,'o-',label='Threshold error');ax.loglog(e.Nx,e.temporal_eigenvalue,'s-',label='Temporal error');ax.loglog(e.Nx,e.threshold_eigenvalue.iloc[0]*(100/e.Nx)**2,'k--',label='N^-2 reference');ax.set(xlabel='Nx',ylabel='Absolute error from zero',title='Critical eigenvalue convergence');ax.legend();ax.grid(alpha=.2);fig.savefig(FIG/'Critical_eigenvalue_convergence.png');plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(10,3.4),layout='constrained',sharey=True)
    for ax,d in zip(axs,(.05,.1,.2)):
        for ep in (1e-3,1e-4,1e-5):t,y=traces[d,ep];ax.plot(t,y,label=f'eps={ep:g}')
        lam=eig[(eig.Nx==800)&(eig.d3==d)].temporal_eigenvalue.iloc[0] if d!=.1 else 0;ax.plot(t,lam*t,'k--',label='Slope reference');ax.set(title=f'd3={d:g}',xlabel='Time');ax.grid(alpha=.2)
    axs[0].set_ylabel('log(max V / initial max V)');axs[0].legend(fontsize=7);fig.savefig(FIG/'Virus_growth_and_decay.png');plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,3),layout='constrained')
    for d in (.05,.1,.2):
        a=df[(df.d3==d)&(df.Nx==100)&(df.dt==.01)].sort_values('epsilon');ax.semilogx(a.epsilon,a.abs_error_20_40,'o-',label=f'd3={d:g}')
    ax.set(xlabel='Perturbation amplitude',ylabel='Absolute slope error',title='Amplitude sensitivity, t=20–40');ax.legend();ax.grid(alpha=.2);fig.savefig(FIG/'Amplitude_sensitivity.png');plt.close(fig)
    fig,axs=plt.subplots(3,2,figsize=(8,7),layout='constrained')
    for j,d in enumerate((.05,.1,.2)):
        for k,(x,mask) in enumerate([('Nx',df.dt==.01),('dt',df.Nx==100)]):
            a=df[(df.d3==d)&(df.epsilon==1e-4)&mask].sort_values(x);ax=axs[j,k];ax.plot(a[x],a.rate_5_20,'o-');ax.set(title=f'd3={d:g}',xlabel=x,ylabel='Fitted rate');ax.ticklabel_format(axis='y',style='plain',useOffset=False);ax.grid(alpha=.2)
    fig.savefig(FIG/'Resolution_sensitivity.png');plt.close(fig)
if __name__=='__main__':main()
