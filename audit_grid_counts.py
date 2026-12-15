"""Exact-decimal audit of numerical brackets and original archived values.
Usage: python audit_grid_counts.py corrected_results.csv original.zip [recomputed_grid.csv]
The counts are numerical diagnostics, not formally interval-certified bounds.
"""
from fractions import Fraction as Q
import csv,sys,zipfile
from collections import Counter
def load_results(path):
    with open(path,newline="") as f:
        rows=list(csv.DictReader(f))
    d={(int(r["bins"]),Q(r["mu"])):r for r in rows}
    assert len(rows)==len(d)==90
    return d
def classify(r):
    a,l,u=map(Q,(r["archive_Hmin"],r["H_lower"],r["H_upper"]))
    assert l<=u
    tol=Q("0.00001")
    return "above" if a-u>tol else "below" if l-a>tol else "within"
final=load_results(sys.argv[1])
with zipfile.ZipFile(sys.argv[2]) as z:
    archive={}
    for d in (2,4,8):
        name=next(n for n in z.namelist() if n.endswith(f"/Hmin_bpks_{d}bins.csv"))
        x,y=list(csv.reader(z.read(name).decode().splitlines()))
        assert len(x)==len(y)==30
        archive.update({(d,Q(a.strip())):Q(b.strip()) for a,b in zip(x,y)})
assert set(final)==set(archive)
assert all(Q(r["archive_Hmin"])==archive[k] for k,r in final.items())
print("All 90 archived parameter/value pairs match exactly.")
for d in (2,4,8):
    rows=[r for (n,x),r in final.items() if n==d]
    counts=Counter(classify(r) for r in rows)
    conv=sum(r["converged"]=="True" for r in rows)
    print(d,"bins:",dict(counts),"converged:",conv)
    assert sum(counts.values())==30
    if d==8:
        x=[Q(r["mu"]) for r in rows if classify(r)=="above"]
        assert len(x)==13
        unresolved=[r for r in rows if r["converged"]=="False"]
        assert len(unresolved)==6 and all(classify(r)=="below" for r in unresolved)
        print("All six nonconverged eight-bin rows are below the numerical lower endpoint.")
        print("above mu range:",float(min(x)),float(max(x)))
if len(sys.argv)>3:
    repeated=load_results(sys.argv[3])
    assert set(repeated)==set(final)
    assert all(Q(r["archive_Hmin"])==archive[k] for k,r in repeated.items())
    assert all(classify(final[k])==classify(repeated[k]) for k in final)
    mx=max(abs(Q(final[k][s])-Q(repeated[k][s])) for k in final for s in ("H_lower","H_upper"))
    print("All 90 classifications reproduced on rerun; max endpoint change:",float(mx))
