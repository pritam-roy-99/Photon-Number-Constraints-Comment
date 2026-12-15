"""Full Fig. 2 min-entropy audit using adaptive linear outer approximations.
Usage: python recompute.py REPOSITORY.zip
Requires numpy scipy matplotlib. All numeric bounds are floating-point estimates,
not interval certificates. The independent verify_certificate.py is high precision.
"""
import csv, sys, zipfile, io
from pathlib import Path
import numpy as np
from scipy.special import erf, erfinv, ndtr
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def probs(n,mu):
    r=np.sqrt(2*mu); s=r-erfinv((erf(r)-1)/2)
    edge=np.r_[-np.inf,np.arange(1-n//2,n//2)*s,np.inf]
    # stable Gaussian tails using reflection for positive intervals
    z=np.sqrt(2)*(edge-r)
    p=np.where(z[:-1]>0, ndtr(-z[:-1])-ndtr(-z[1:]),ndtr(z[1:])-ndtr(z[:-1]))
    p/=p.sum()
    return p,p[::-1].copy()

def solve(n,mu,tol=8e-7,limit=150):
    p,q=probs(n,mu); c=2*np.exp(-mu)-1; N=n*n
    # x=(A.flat,B.flat,T.flat), T<= (k A+B/k)/2 for all k>0
    eq=np.zeros((3*n,3*N))
    for b in range(n):
        eq[b,b:N:n]=1;eq[n+b,N+b:2*N:n]=1
    for g in range(n):
        eq[2*n+g,g*n:(g+1)*n]=1;eq[2*n+g,N+g*n:N+(g+1)*n]=-1
    rhs=np.r_[p,q,np.zeros(n)]
    obj=np.zeros(3*N);obj[np.arange(n)*(n+1)]=-1
    cut=[(i,k) for i in range(N) for k in [0.001,0.01,.1,.3,1,3,10,100,1000]]
    honest=np.outer(np.full(n,1/n),p),np.outer(np.full(n,1/n),q)
    F0=np.sqrt(honest[0]*honest[1]).sum()
    best=0.; upper=1.; best_margin=0.; best_A=A0=honest[0]; best_B=honest[1]
    # Deterministic generating outcome: diagonal A and transport B.
    diag=np.minimum(p,q); Bdet=np.diag(diag)
    surplus=p-diag; deficit=q-diag
    if surplus.sum()>0: Bdet+=np.outer(surplus,deficit)/surplus.sum()
    Fdet=np.sqrt(p*diag).sum()
    if Fdet>=c+2e-10:
        return 1.,1.,0,Fdet-c,np.diag(p),Bdet
    for it in range(limit):
        ri=[0]*N;ci=list(range(2*N,3*N));val=[-1.]*N
        for j,(i,k) in enumerate(cut,1):
            ri.extend([j,j,j]);ci.extend([i,N+i,2*N+i]);val.extend([-k/2,-1/(2*k),1])
        mat=coo_matrix((val,(ri,ci)),shape=(len(cut)+1,3*N)).tocsr()
        res=linprog(obj,A_ub=mat,b_ub=np.r_[-c,np.zeros(len(cut))],A_eq=eq,b_eq=rhs,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not res.success: raise RuntimeError((n,mu,res.message))
        upper=min(upper,-res.fun)
        A,B,T=res.x.reshape(3,n,n)
        # Nonnegative LP candidate; normalize columns, then enforce common row
        # masses by moving B mass between rows, preserving each column.
        A=np.maximum(A,0);B=np.maximum(B,0)
        A*=p/np.maximum(A.sum(0),1e-300); B*=q/np.maximum(B.sum(0),1e-300)
        delta=A.sum(1)-B.sum(1)
        for i in np.where(delta>0)[0]:
            for j in np.where(delta<0)[0]:
                amount=min(delta[i],-delta[j])
                if amount<=0: continue
                move=B[j]*amount/B[j].sum()
                B[j]-=move;B[i]+=move;delta[i]-=amount;delta[j]+=amount
        F=np.sqrt(np.maximum(A*B,0)).sum()
        # Concavity yields explicit feasible mixture with honest decomposition.
        eps=2e-10
        t=np.clip((c+eps-F)/(F0-F),0,1) if F<c+eps else 0
        Af=(1-t)*A+t*honest[0];Bf=(1-t)*B+t*honest[1]
        Ff=np.sqrt(np.maximum(Af*Bf,0)).sum()
        residual=max(np.max(abs(Af.sum(0)-p)),np.max(abs(Bf.sum(0)-q)),np.max(abs(Af.sum(1)-Bf.sum(1))))
        G=np.trace(Af)
        if residual<1e-10 and Ff>=c-1e-12 and G>best:
            best=G;best_margin=Ff-c;best_A=Af.copy();best_B=Bf.copy()
        if upper-best<tol:break
        # Add AM-GM tangent at the current ratio where T exceeds true coefficient
        ar,br,tr=res.x.reshape(3,N)
        for i in np.where(tr-np.sqrt(np.maximum(ar*br,0))>1e-10)[0]:
            k=np.clip(np.sqrt(max(br[i],1e-15)/max(ar[i],1e-15)),1e-5,1e5)
            cut.append((i,k))
    return best,upper,it+1,best_margin,best_A,best_B

def main():
    path=sys.argv[1]; out=Path(__file__).resolve().parent
    rows=[]; certificates={}
    with zipfile.ZipFile(path) as z:
        for n in (2,4,8):
            name=next(s for s in z.namelist() if s.endswith(f'Hmin_bpks_{n}bins.csv'))
            mu,H=np.loadtxt(io.BytesIO(z.read(name)),delimiter=',')
            for x,h in zip(mu,H):
                lo,hi,it,margin,A,B=solve(n,x)
                certificates[f"n{n}_i{len(rows)%30}_A"]=A;certificates[f"n{n}_i{len(rows)%30}_B"]=B
                row=[n,x,h,-np.log2(max(hi,1e-300)),-np.log2(max(lo,1e-300)),lo,hi,it,margin]
                rows.append(row)
                print(n, f'{x:.6f}', f'{h:.8f}',f'{row[3]:.8f}',f'{row[4]:.8f}',it,flush=True)
    np.savez_compressed(out/'attack_matrices.npz',**certificates)
    with (out/'audit_results.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['bins','mu','archive_H','H_lower_numeric','H_upper_numeric','G_feasible','G_LP_upper','iterations','fidelity_margin']);w.writerows(rows)
    fig,ax=plt.subplots(2,1,figsize=(6.5,6.1),sharex=True,gridspec_kw={'height_ratios':[2,1]})
    colors={2:'#2364aa',4:'#bb4430',8:'#138a72'}
    for n in (2,4,8):
        a=np.array([r for r in rows if r[0]==n]);x=a[:,1];c=colors[n]
        ax[0].plot(x,a[:,2],'o',ms=3,mfc='none',mec=c,label=f'{n} bins: archive')
        ax[0].plot(x,a[:,4],'-',lw=1.25,color=c,label=f'{n} bins: feasible attack')
        ax[0].fill_between(x,a[:,3],a[:,4],color=c,alpha=.15)
        ax[1].plot(x,a[:,2]-a[:,4],'-o',ms=2.2,lw=1,color=c,label=f'{n} bins')
        ax[1].fill_between(x,a[:,2]-a[:,4],a[:,2]-a[:,3],color=c,alpha=.16)
    ax[0].set_ylabel(r'$H_{\min}$ (bits)');ax[0].legend(ncol=2,fontsize=8,frameon=False)
    ax[1].axhline(0,color='0.4',lw=.8);ax[1].set_ylabel('Archive minus attack\nupper bound (bits)');ax[1].set_xlabel(r'Mean photon number $\mu$')
    for a in ax:a.grid(alpha=.2);a.tick_params(direction='in');a.set_xlim(0,.49)
    fig.tight_layout();fig.savefig(out/'comparison.pdf');fig.savefig(out/'comparison.png',dpi=220)
if __name__=='__main__':main()
