"""Reproduce the explicit eight-bin certificate without an SDP solver.

Usage: python verify_explicit_certificate.py [Energy_restricted_QRNG-main.zip]
Requires mpmath. With the optional original repository ZIP, the script also
checks the reported data point directly in Hmin_bpks_8bins.csv.
Selected off-diagonal masses are decimal rationals; remaining
entries follow from the exact bin probabilities and marginal constraints.
"""
import sys
import csv
import zipfile
import mpmath as mp

mp.mp.dps = 80
m = mp.mpf
n = 8
mu = m("0.236061950059453")
root = mp.sqrt(2 * mu)
s = root - mp.erfinv((mp.erf(root) - 1) / 2)
edges = [-mp.inf] + [j*s for j in range(-3, 4)] + [mp.inf]
p = [(mp.erf(edges[j+1]-root)-mp.erf(edges[j]-root))/2 for j in range(n)]
q = [(mp.erf(edges[j+1]+root)-mp.erf(edges[j]+root))/2 for j in range(n)]
A = mp.zeros(n)
B = mp.zeros(n)
A[4,1], A[4,2], A[4,3] = map(m, [".000259", ".003429", ".002377"])
A[5,2], A[5,3] = map(m, [".003887", ".004528"])
A[6,0], A[6,1], A[6,2] = p[0], p[1]-A[4,1], m(".001097")
A[7,3] = m(".000135")
for j in range(n):
    A[j,j] = p[j] - sum(A[i,j] for i in range(n))
r = [sum(A[i,j] for j in range(n)) for i in range(n)]

B[2,2], B[3,3] = r[2], r[3]
B[4,1], B[4,2], B[4,4] = m(".04702"), m(".13369"), q[4]
B[4,3] = r[4] - sum(B[4,j] for j in range(n))
B[6,0], B[6,1], B[6,6] = q[0], q[1]-B[4,1], q[6]
B[6,2] = r[6] - sum(B[6,j] for j in range(n))
B[7,7], B[7,3] = q[7], r[7]-q[7]
for j in (2,3,5):
    B[5,j] = q[j] - sum(B[i,j] for i in range(n))

tol = m("1e-70")
residual = max(
    [abs(sum(A[i,j] for i in range(n))-p[j]) for j in range(n)]
    + [abs(sum(B[i,j] for i in range(n))-q[j]) for j in range(n)]
    + [abs(sum(B[i,j] for j in range(n))-r[i]) for i in range(n)]
)
assert min(A) >= -tol and min(B) >= -tol
assert residual < tol
F = sum(mp.sqrt(max(0,A[i,j])*max(0,B[i,j])) for i in range(n) for j in range(n))
F_required = 2*mp.exp(-mu)-1
G = sum(A[i,i] for i in range(n))
h_upper = -mp.log(G,2)
h_reported = m("0.0253775585436198")
if len(sys.argv)>1:
    with zipfile.ZipFile(sys.argv[1]) as z:
        name = next(nm for nm in z.namelist() if nm.endswith("/Hmin_bpks_8bins.csv"))
        rows = list(csv.reader(z.read(name).decode().splitlines()))
    ix = [m(s.strip()) for s in rows[0]].index(mu)
    h_reported = m(rows[1][ix].strip())
assert F > F_required
assert h_upper < h_reported
for name, value in [
    ("mean photon number",mu),("bin spacing",s),
    ("maximum marginal residual",residual),
    ("minimum A entry",min(A)),("minimum B entry",min(B)),
    ("required coefficient",F_required),("achieved coefficient",F),
    ("coefficient margin",F-F_required),
    ("vacuum population", (1+F)/2),
    ("required vacuum population",mp.exp(-mu)),
    ("feasible guessing probability",G),
    ("guessing probability implied by reported entropy",2**(-h_reported)),
    ("upper bound on true min entropy",h_upper),
    ("reported min entropy",h_reported),
    ("difference",h_reported-h_upper),
    ("relative reduction (%)",100*(h_reported-h_upper)/h_reported),
]:
    print(f"{name:51s} {mp.nstr(value,28)}")
print("\nCertificate A (rows g, columns b):")
print(mp.nstr(A,15))
print("\nCertificate B (rows g, columns b):")
print(mp.nstr(B,15))
