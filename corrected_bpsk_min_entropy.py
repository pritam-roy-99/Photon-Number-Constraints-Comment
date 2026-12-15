"""Exact-model BPSK min-entropy bounds, for two preparations and one POVM.

Mathematical model: symmetric average vacuum constraint p_vac >= exp(-mu)
on both preparations, arbitrary shared CLASSICAL side information.
No Fock-space truncation, SDP moment hierarchy, or MOSEK license.

The exact optimization is a second-order cone program. We solve successive
linear outer approximations, check the dual inequality with a residual
correction, and repair the primal attack at high precision.
Physical inputs and elementary functions are evaluated at high precision,
not with formal interval arithmetic; the returned bounds are numerical.

Usage:
  python corrected_bpsk_min_entropy.py --mu 0.236061950059453 --bins 8
  python corrected_bpsk_min_entropy.py --archive ORIGINAL.zip --csv results.csv
Dependencies: numpy, scipy, mpmath
"""
import argparse
import csv
import io
import json
import zipfile
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

mp.mp.dps = 80


def bpsk_probabilities(mu, bins):
    """Default symmetric binning of released code, at unit efficiency."""
    mu = mp.mpf(str(mu))
    if not mp.isfinite(mu) or mu < 0 or bins not in (2, 4, 8):
        raise ValueError("Require finite mu >= 0 and bins = 2, 4 or 8.")
    r = mp.sqrt(2 * mu)
    s = r - mp.erfinv((mp.erf(r) - 1) / 2)
    edges = [-mp.inf] + [j*s for j in range(1-bins//2, bins//2)] + [mp.inf]
    # erfc for positive tails avoids cancellation.
    def interval(lo, hi):
        if lo >= 0:
            return (mp.erfc(lo)-mp.erfc(hi))/2
        return (mp.erf(hi)-mp.erf(lo))/2
    p = [interval(edges[j]-r, edges[j+1]-r) for j in range(bins)]
    p = [x/sum(p) for x in p]
    return p, p[::-1], 2*mp.exp(-mu)-1


def fidelity(A, B):
    return sum(mp.sqrt(max(0,a)*max(0,b)) for a,b in zip(A,B))


def repair(A0, B0, p, q, c):
    """Construct a physical candidate by exact-form marginal repair and mixing."""
    d = len(p)
    A = mp.matrix([[mp.mpf(max(0,float(x))) for x in row] for row in A0])
    B = mp.matrix([[mp.mpf(max(0,float(x))) for x in row] for row in B0])
    for M, target in ((A,p), (B,q)):
        for j in range(d):
            total = sum(M[i,j] for i in range(d))
            for i in range(d):
                M[i,j] = M[i,j]*target[j]/total if total else target[j]/d
    delta = [sum(A[i,j]-B[i,j] for j in range(d)) for i in range(d)]
    for i in range(d):
        for j in range(d):
            if delta[i] <= 0 or delta[j] >= 0:
                continue
            amount = min(delta[i], -delta[j])
            mass = sum(B[j,k] for k in range(d))
            if mass <= 0:
                raise ArithmeticError("Invalid row repair.")
            for k in range(d):
                moved = B[j,k]*amount/mass
                B[j,k] -= moved
                B[i,k] += moved
            delta[i] -= amount
            delta[j] += amount
    F = fidelity(A,B)
    F0 = sum(mp.sqrt(a*b) for a,b in zip(p,q))
    if F0 < c-mp.mpf("1e-70"):
        raise ValueError("Incompatible observed distributions and vacuum bound.")
    target = min(c+mp.mpf("1e-13"), F0)
    if F < target:
        t = (target-F)/(F0-F)
        for i in range(d):
            for j in range(d):
                A[i,j] = (1-t)*A[i,j]+t*p[j]/d
                B[i,j] = (1-t)*B[i,j]+t*q[j]/d
    F = fidelity(A,B)
    err = max([abs(sum(A[i,j] for i in range(d))-p[j]) for j in range(d)]
              + [abs(sum(B[i,j] for i in range(d))-q[j]) for j in range(d)]
              + [abs(sum(A[i,j]-B[i,j] for j in range(d))) for i in range(d)])
    if min(A)<-mp.mpf("1e-70") or min(B)<-mp.mpf("1e-70") or err>mp.mpf("1e-70") or F<c-mp.mpf("1e-70"):
        raise ArithmeticError("Primal feasibility verification failed.")
    return sum(A[i,i] for i in range(d)), F-c, err, A, B


def dual_bound(y, z, cuts, p, q, c):
    """Safe-form LP objective bound, evaluated at 80-digit precision.

    Minimize f^T x with E x = b, U x <= h, 0<=x<=1.
    For any y and z<=0, f^T x >= b^T y + h^T z
                          + sum_i min(0, f_i-(E^T y+U^T z)_i).
    This explicitly corrects stationarity residuals: the returned guessing
    upper bound is NOT simply the solver's reported primal objective.
    """
    d=len(p); N=d*d
    y=[mp.mpf(float(v)) for v in y]
    z=[min(mp.mpf(0),mp.mpf(float(v))) for v in z]
    r=[mp.mpf(0)]*(3*N)
    for g in range(d):
        for b in range(d):
            i=g*d+b
            r[i]=-int(g==b)-y[b]-y[2*d+g]
            r[N+i]=-y[d+b]+y[2*d+g]
            r[2*N+i]=z[0]  # U first row is -sum(T)
    for j,(i,k0) in enumerate(cuts,1):
        k=mp.mpf(float(k0))
        r[i]+=z[j]*k/2
        r[N+i]+=z[j]/(2*k)
        r[2*N+i]-=z[j]
    bound=-(sum(y[j]*p[j]+y[d+j]*q[j] for j in range(d))-c*z[0]+sum(min(0,v) for v in r))
    return min(mp.mpf(1),bound+mp.mpf("1e-60"))


def solve(mu, bins, gap_tol=1e-6, max_iterations=150):
    """Return bounds, diagnostics, and a feasible attack matrix pair."""
    p,q,c=bpsk_probabilities(mu,bins)
    d=len(p); N=d*d
    D=mp.diag(p)
    diag=[min(a,b) for a,b in zip(p,q)]
    Bdet=mp.diag(diag)
    surplus=[p[j]-diag[j] for j in range(d)]
    deficit=[q[j]-diag[j] for j in range(d)]
    mass=sum(surplus)
    if mass:
        for g in range(d):
            for b in range(d):
                Bdet[g,b]+=surplus[g]*deficit[b]/mass
    Fdet=fidelity(D,Bdet)
    if Fdet>=c:
        return dict(G_lower=mp.mpf(1),G_upper=mp.mpf(1),H_lower=mp.mpf(0),
                    H_upper=mp.mpf(0),gap=mp.mpf(0),margin=Fdet-c,
                    residual=mp.mpf(0),iterations=0,converged=True,A=D,B=Bdet)
    E=np.zeros((3*d,3*N))
    for b in range(d):
        E[b,b:N:d]=1; E[d+b,N+b:2*N:d]=1
    for g in range(d):
        E[2*d+g,g*d:(g+1)*d]=1
        E[2*d+g,N+g*d:N+(g+1)*d]=-1
    rhs=np.r_[[float(v) for v in p+q],np.zeros(d)]
    f=np.zeros(3*N);f[np.arange(d)*(d+1)]=-1
    cuts=[(i,k) for i in range(N) for k in (.001,.01,.1,.3,1.,3.,10.,100.,1000.)]
    pfloat=np.array(p,dtype=float);qfloat=np.array(q,dtype=float)
    best=repair(np.tile(pfloat/d,(d,1)),np.tile(qfloat/d,(d,1)),p,q,c)
    upper=mp.mpf(1)
    for it in range(1,max_iterations+1):
        ri=[0]*N;ci=list(range(2*N,3*N));val=[-1.]*N
        for j,(i,k) in enumerate(cuts,1):
            ri.extend([j,j,j]);ci.extend([i,N+i,2*N+i]);val.extend([-k/2,-1/(2*k),1])
        U=coo_matrix((val,(ri,ci)),shape=(len(cuts)+1,3*N)).tocsr()
        result=linprog(f,A_ub=U,b_ub=np.r_[-float(c),np.zeros(len(cuts))],
                       A_eq=E,b_eq=rhs,bounds=(0,1),method="highs",
                       options={"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
        if not result.success:
            raise RuntimeError(f"LP failed: {result.message}")
        A,B,T=result.x.reshape(3,d,d)
        # Only expensive high-precision evaluations that can improve bounds.
        if np.trace(A)>float(best[0]):
            trial=repair(A,B,p,q,c)
            if trial[0]>best[0]:
                best=trial
        if -result.fun < float(upper)+1e-5:
            upper=min(upper,dual_bound(result.eqlin.marginals,result.ineqlin.marginals,cuts,p,q,c))
        if upper<best[0]-mp.mpf("1e-60"):
            raise ArithmeticError("Numerical bound ordering failed.")
        if upper-best[0]<=gap_tol:
            break
        ar,br,tr=result.x.reshape(3,N)
        new=[]
        for i in np.where(tr-np.sqrt(np.maximum(ar*br,0))>1e-10)[0]:
            k=float(np.clip(np.sqrt(max(br[i],1e-15)/max(ar[i],1e-15)),1e-5,1e5))
            new.append((int(i),k))
        if not new:
            break
        cuts.extend(new)
    G,margin,err,A,B=best
    upper=max(G,upper)
    return dict(G_lower=G,G_upper=upper,H_lower=-mp.log(upper,2),H_upper=-mp.log(G,2),
                gap=upper-G,margin=margin,residual=err,iterations=it,
                converged=bool(upper-G<=gap_tol),A=A,B=B)


def row(mu,bins,result,archive=None):
    fields={"bins":bins,"mu":str(mu)}
    if archive is not None:
        fields["archive_Hmin"]=archive
    for k in ("G_lower","G_upper","H_lower","H_upper","gap","margin","residual","iterations","converged"):
        v=result[k]
        fields[k]=mp.nstr(v,24) if isinstance(v,mp.mpf) else v
    return fields


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mu",default="0.236061950059453")
    ap.add_argument("--bins",type=int,choices=(2,4,8),default=8)
    ap.add_argument("--archive",type=Path,help="Original repository ZIP (all 90 min-entropy points).")
    ap.add_argument("--csv",type=Path,default=Path("corrected_results.csv"))
    ap.add_argument("--certificate",type=Path,help="Export the feasible attack for a single point as JSON.")
    ap.add_argument("--tol",type=float,default=1e-6)
    ap.add_argument("--max-iterations",type=int,default=150)
    args=ap.parse_args()
    if not (0<args.tol<1) or args.max_iterations<1:
        ap.error("Require 0<tol<1 and positive max-iterations.")
    if args.archive:
        if args.certificate:
            ap.error("--certificate is only for single-point calculations.")
        rows=[]
        with zipfile.ZipFile(args.archive) as z:
            for d in (2,4,8):
                name=next(n for n in z.namelist() if n.endswith(f"/Hmin_bpks_{d}bins.csv"))
                mu,h=list(csv.reader(io.StringIO(z.read(name).decode())))
                for x,y in zip(mu,h):
                    r=solve(x.strip(),d,args.tol,args.max_iterations)
                    a=row(x.strip(),d,r,y.strip());rows.append(a)
                    print(a,flush=True)
        with args.csv.open("w",newline="") as stream:
            w=csv.DictWriter(stream,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    else:
        r=solve(args.mu,args.bins,args.tol,args.max_iterations)
        for k,v in row(args.mu,args.bins,r).items():
            print(f"{k:15s} {v}")
        if args.certificate:
            d=args.bins
            p,q,c=bpsk_probabilities(args.mu,d)
            encode=lambda M: [[mp.nstr(M[i,j],75) for j in range(d)] for i in range(d)]
            info=row(args.mu,d,r)
            info.update(A=encode(r["A"]), B=encode(r["B"]), p=[mp.nstr(v,75) for v in p],q=[mp.nstr(v,75) for v in q],fidelity_required=mp.nstr(c,75))
            args.certificate.write_text(json.dumps(info,indent=2)+"\n")
        if not r["converged"]:
            print("WARNING: target gap not reached; use the actual bracket, not a midpoint.")

if __name__=="__main__":
    main()
