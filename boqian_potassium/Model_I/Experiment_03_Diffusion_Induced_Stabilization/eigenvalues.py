"""Independent symmetric tridiagonal reduction of the radial eigenproblems."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
from scipy.sparse import diags,bmat,eye
ROOT=Path(__file__).resolve().parent

def calculate(N,d):
    h=1/N; r=(np.arange(N)+.5)*h; rf=np.arange(N+1)*h
    q=1+(1-r*r)**2; A=.5*(1-.8*(2*r*r-1)/q)
    l=rf[:-1]/(r*h*h); u=rf[1:]/(r*h*h); l[0]=u[-1]=0
    diag=-l-u; off=np.sqrt(u[:-1]*l[1:]); w=np.sqrt(r)
    L=diags([l[1:],diag,u[:-1]],[-1,0,1],format='csr'); D=diags(A); I=eye(N)
    def largest(potential,vector=False):
        return eigh_tridiagonal(d*diag+potential,d*off,select='i',select_range=(N-1,N-1),eigvals_only=not vector)
    mu,v=largest(2*A-1,True); mu=mu[0]; v=v[:,0]/w; v/=np.linalg.norm(v)
    # Eliminate infected cells: i=A V/(1+lambda), lambda>-1.
    def f(lam):return largest(3*A/(1+lam)-1-A)[0]-lam
    lam=brentq(f,-.9,2,xtol=1e-13)
    _,v2=largest(3*A/(1+lam)-1-A,True); V=v2[:,0]/w
    vec=np.r_[A*V/(1+lam),V]; vec/=np.linalg.norm(vec)
    M=bmat([[-I,D],[3*I,d*L-I-D]],format='csr')
    rm=np.linalg.norm((d*L+2*D-I)@v-mu*v); rt=np.linalg.norm(M@vec-lam*vec)
    assert rm<1e-7 and rt<1e-7
    assert min(abs(v))>0 and (np.all(v>0) or np.all(v<0))
    assert np.all(vec>0) or np.all(vec<0)
    return dict(Nx=N,d3=d,threshold_eigenvalue=mu,temporal_eigenvalue=lam,threshold_residual=rm,temporal_residual=rt)

def main():
    df=pd.DataFrame([calculate(n,d) for n in (100,200,400,800) for d in (.05,.1,.2)])
    old=pd.read_csv(ROOT/'Analysis/Independent_Eigenvalues.csv'); cols=['threshold_eigenvalue','temporal_eigenvalue']
    assert np.array_equal(old[['Nx','d3']],df[['Nx','d3']]); error=(old[cols]-df[cols]).abs(); assert error.to_numpy().max()<1e-8
    df.to_csv(ROOT/'Analysis/Recomputed_Eigenvalues.csv',index=False)
    error.assign(Nx=df.Nx,d3=df.d3).to_csv(ROOT/'Analysis/Eigenvalue_Reconciliation.csv',index=False)
    print(df.to_string(index=False));print('Maximum eigenvalue difference:',error.to_numpy().max())
if __name__=='__main__':main()
