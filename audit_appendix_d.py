"""Check the intended published Appendix D against pinned upstream code and our code.
Usage: python audit_appendix_d.py original.zip corrected_bpsk_min_entropy.py
Requires numpy, scipy, mpmath. This is a numerical cross-check, not an interval proof.
The separate verify_rational_certificate.py provides the rigorous eight-bin proof.
Only the selected numerical function definitions are executed, not the optimizer.
"""
import ast
import csv
import hashlib
import math
import sys
import zipfile
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy import special

mp.mp.dps = 80
def git_blob_sha(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()

def select_functions(source, names, env):
    tree = ast.parse(source)
    defs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
    assert {n.name for n in defs} == set(names)
    exec(compile(ast.Module(body=defs, type_ignores=[]), "<selected functions>", "exec"), env)
    return env

with zipfile.ZipFile(sys.argv[1]) as z:
    raw = z.read(next(n for n in z.namelist() if n.endswith("/Energy_restriced_QRNG_main.py")))
    assert git_blob_sha(raw) == "59da9196034e0cd421d32d9f807b4924060c5a89"
    grids = {d: list(csv.reader(z.read(next(n for n in z.namelist() if n.endswith(f"/Hmin_bpks_{d}bins.csv"))).decode().splitlines()))[0] for d in (2,4,8)}
# Compatibility for old np.math spelling removed in NumPy 2.
if not hasattr(np, "math"):
    np.math = math
up = select_functions(raw.decode(), {"BPKS_probs","p_alpha","p_alpha_nphotons","p_click"},
                      {"np":np,"sps":special,"eta":1.0})
our_raw = Path(sys.argv[2]).read_bytes()
assert git_blob_sha(our_raw) == "1a5bd7fab935c06a2c4cb2e6d534a3b93c3ab438"
ours = select_functions(our_raw.decode(), {"bpsk_probabilities"}, {"mp":mp})
max_up = 0.0
max_ours = mp.mpf(0)
max_eq = mp.mpf(0)
max_vac = 0.0
n = 0
for d, grid in grids.items():
    for mu_s in grid:
        mu = mp.mpf(mu_s.strip())
        a = mp.sqrt(mu)
        r = mp.sqrt(2)*a
        s = r - mp.erfinv((mp.erf(r)-1)/2)
        edges = [-mp.inf] + [j*s for j in range(1-d//2,d//2)] + [mp.inf]
        assert s > 0 and all(x < y for x,y in zip(edges,edges[1:]))
        # D1 squared wavefunction, integrated via its antiderivative.
        exact = [[(mp.erf(hi-sign*r)-mp.erf(lo-sign*r))/2 for lo,hi in zip(edges,edges[1:])] for sign in (1,-1)]
        # D2 corrected sign, D4 four printed probabilities, and D5 equal-bin condition.
        cdf = lambda x: (1+mp.erf(x))/2
        four = [[cdf(-s-r), cdf(-r)-cdf(-s-r)], [cdf(r-s), cdf(r)-cdf(r-s)]]
        d4 = [[(1-mp.erf(r+s))/2, (mp.erf(s+r)-mp.erf(r))/2],
              [(1+mp.erf(r-s))/2, (mp.erf(s-r)+mp.erf(r))/2]]
        max_eq = max(max_eq, abs(four[1][0]-four[1][1]),
                     *(abs(four[k][j]-d4[k][j]) for k in range(2) for j in range(2)))
        if d == 2:
            max_eq = max(max_eq, abs(exact[0][0]-(1-mp.erf(r))/2))
        assert all(abs(sum(p)-1)<mp.mpf("1e-75") and min(p)>=0 for p in exact)
        assert max(abs(x-y) for x,y in zip(exact[0],reversed(exact[1])))<mp.mpf("1e-75")
        # Reproduce the released driver's amplitude ordering.
        af = np.sqrt(float(mu))
        amp = [af*np.exp(1j*(2*np.pi/2*(2*x+1)/2-np.pi/2)) for x in range(2)]
        arr = up["BPKS_probs"](d,2,1,amp.copy(),None)
        max_up = max(max_up, max(abs(arr[b,x,0]-float(exact[x][b])) for x in range(2) for b in range(d)))
        p,q,need = ours["bpsk_probabilities"](mu_s.strip(),d)
        max_ours = max(max_ours, *(abs(v-w) for p0,p1 in zip((p,q),exact) for v,w in zip(p0,p1)), abs(need-(2*mp.exp(-mu)-1)))
        max_vac = max(max_vac, abs(up["p_alpha_nphotons"](amp[0],0)-float(mp.exp(-mu))), abs(up["p_click"](amp[0])-float(1-mp.exp(-mu))))
        n += 1
assert n == 90 and max_up < 2e-14 and max_ours < mp.mpf("1e-75") and max_eq < mp.mpf("1e-75") and max_vac < 2e-14
# Independent direct quadrature at the certificate point (no erf antiderivative).
mu = mp.mpf("0.236061950059453")
r = mp.sqrt(2*mu)
s = r-mp.erfinv((mp.erf(r)-1)/2)
edges = [-mp.inf]+[j*s for j in range(-3,4)]+[mp.inf]
p,q,_=ours["bpsk_probabilities"](str(mu),8)
quadrature_err = max(abs(mp.quad(lambda x: mp.exp(-(x-sign*r)**2)/mp.sqrt(mp.pi),[lo,hi])-target[b])
                     for sign,target in ((1,p),(-1,q)) for b,(lo,hi) in enumerate(zip(edges,edges[1:])))
assert quadrature_err < mp.mpf("1e-65")
print(f"Archive grid: {n} points, 30 each for 2, 4, 8 bins")
print(f"Upstream code vs D1 integrated probabilities: max absolute difference {max_up:.3e}")
print(f"Corrected code vs D1 probabilities and vacuum condition: {mp.nstr(max_ours,4)}")
print(f"D2 (corrected), D4, D5 identities: {mp.nstr(max_eq,4)}")
print(f"Upstream vacuum and nonvacuum probabilities: {max_vac:.3e}")
print(f"Direct D1 quadrature vs corrected code, eight-bin certificate: {mp.nstr(quadrature_err,4)}")
print("All checks PASS. Historical run configuration is not established.")
