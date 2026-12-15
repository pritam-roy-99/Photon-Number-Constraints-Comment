"""Check Shannon archive against feasible attacks obtained from min-entropy
optimization; this is NOT an optimization of conditional Shannon entropy.
Usage: python check_shannon_attacks.py REPOSITORY.zip
"""
import sys,zipfile,io,csv
from pathlib import Path
import numpy as np
from scipy.special import xlogy
from recompute import solve
root=Path(__file__).resolve().parent
z=zipfile.ZipFile(sys.argv[1])
def load(name):
    return np.loadtxt(io.BytesIO(z.read(next(s for s in z.namelist() if s.endswith('/'+name)))),delimiter=',')
rows=[]
for d in (2,4,8):
    if d==8:
        sh=np.concatenate([load(f'H_output_BPSK_8bins_{a}_{b}.csv') for a,b in [(1,5),(6,10),(11,15),(16,20)]],axis=1)
        alt=np.concatenate([load(f'H_output_BPSK_8bins_{a}_{b}n.csv') for a,b in [(1,5),(6,10),(11,15),(16,20)]],axis=1)
    else:sh=load(f'H_output_BPSK_{d}bins.csv');alt=None
    for k,(mu,h) in enumerate(zip(*sh)):
        lo,hi,it,margin,A,B=solve(d,mu,limit=90)
        H=(xlogy(A.sum(1),A.sum(1)).sum()-xlogy(A,A).sum())/np.log(2)
        rows.append([d,mu,h,H,h-H,alt[1,k] if alt is not None else '',margin])
        print(d,mu,h,H,h-H,flush=True)
with (root/'shannon_attack_checks.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['bins','mu','archive_H','H_feasible_attack','archive_minus_attack','alternative_archive_H','fidelity_margin']);w.writerows(rows)
