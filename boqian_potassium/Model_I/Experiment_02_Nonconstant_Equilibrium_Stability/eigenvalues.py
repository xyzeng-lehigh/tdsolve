"""Independent radial spectral benchmark using a sparse block matrix."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import diags,bmat,eye
from scipy.sparse.linalg import eigs
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
rows=[]
for N in [100,200,400,800]:
 dr=1/N;r=(np.arange(N)+.5)*dr;rf=np.arange(N+1)*dr
 left=rf[:-1]/(r*dr**2);right=rf[1:]/(r*dr**2);left[0]=right[-1]=0
 L=diags([left[1:],-left-right,right[:-1]],[-1,0,1],format='csr');I=eye(N,format='csr')
 for ell in [-.1,.1]:
  q=1+(1-r*r)**2;A=(1+ell)/(2-ell)*(1+ell-.8*(2*r*r-1)/q);D=diags(A,format='csr')
  M=bmat([[-I,D],[3*I,.1*L-I-D]],format='csr');v0=np.r_[A*q/(1+ell),q]
  vals,vecs=eigs(M,k=1,sigma=ell,which='LM',v0=v0,tol=1e-11);lam=vals[0];v=vecs[:,0];v=v*np.sign(v.real.sum());res=np.linalg.norm(M@v-lam*v)
  assert abs(lam.imag)<1e-8 and res<1e-7 and v.real.min()>0 and abs(v.imag).max()<1e-8
  # A positive eigenvector of the irreducible Metzler matrix identifies its spectral bound.
  rows.append(dict(Nx=N,ell=ell,lambda_h=lam.real,abs_error=abs(lam.real-ell),residual=res,min_eigenvector=v.real.min()))
  print(N,ell,lam.real,res)
df=pd.DataFrame(rows);df['observed_order']=np.nan
for ell in [-.1,.1]:
 idx=df.index[df.ell==ell];e=df.loc[idx,'abs_error'].to_numpy();df.loc[idx[1:],'observed_order']=np.log2(e[:-1]/e[1:])
df.to_csv(ROOT/'Analysis/Independent_Eigenvalues.csv',index=False)
fig,ax=plt.subplots(figsize=(7,3),layout='constrained');
for ell,d in df.groupby('ell'):ax.loglog(d.Nx,d.abs_error,'o-',label=f'ell={ell:+g}')
ax.loglog([100,800],[1e-5,1e-5/64],'k--',label='N^-2 reference');ax.set(xlabel='Annular cells',ylabel='Absolute eigenvalue error');ax.legend();ax.grid(alpha=.2);fig.savefig(ROOT/'Figures/Eigenvalue_convergence.png');plt.close(fig)
