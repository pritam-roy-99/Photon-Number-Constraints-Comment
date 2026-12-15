"""Solver-free, exact rational interval certificate for the published 8-bin prescription.

Python 3 standard library only. All assertions use Fraction or integer arithmetic.
Decimal strings in the output are rounded outward, never used as numerical input.
Usage: python verify_rational_certificate.py [original-repo.zip]
"""
from fractions import Fraction as Q
from math import isqrt
from dataclasses import dataclass
from functools import lru_cache
import csv, sys, zipfile

D = 10**36
def down(x): return Q(x.numerator*D//x.denominator,D)
def up(x): return -down(-x)

@dataclass(frozen=True)
class I:
    lo: Q
    hi: Q
    def __post_init__(self):
        assert self.lo <= self.hi
    @staticmethod
    def make(x, y=None):
        if isinstance(x,I): return x
        x=Q(x); y=x if y is None else Q(y)
        return I(down(x),up(y))
    def __add__(self,b):
        b=I.make(b); return I.make(self.lo+b.lo,self.hi+b.hi)
    __radd__=__add__
    def __neg__(self): return I(-self.hi,-self.lo)
    def __sub__(self,b): return self+-I.make(b)
    def __rsub__(self,b): return I.make(b)+-self
    def __mul__(self,b):
        b=I.make(b); t=[x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return I.make(min(t),max(t))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=I.make(b); assert b.lo*b.hi>0
        return self*I.make(1/b.hi,1/b.lo)
    def sqrt(self):
        assert self.lo>=0
        def floor_sqrt(x): return isqrt(x.numerator*D*D//x.denominator)
        return I(Q(floor_sqrt(self.lo),D),Q(floor_sqrt(self.hi)+1,D)) if self.hi else I.make(0)

def atan_small(x):
    # Alternating series, decreasing magnitudes from the first term.
    t=Q(0)
    for n in range(100): t+=(-1)**n*x**(2*n+1)/(2*n+1)
    return I.make(t,t+x**201/201)

PI=16*atan_small(Q(1,5))-4*atan_small(Q(1,239))
ERF_FACTOR=I.make(2)/PI.sqrt()

@lru_cache(None)
def erf_point(x):
    if x<0: return -erf_point(-x)
    # Integrated exponential series. Tail alternating and decreasing once
    # n >= x^2. At n=140 the criterion holds for every evaluation here.
    assert x*x<140
    term=x; partial=Q(0)
    for n in range(140):
        partial+=term/(2*n+1)
        term*= -x*x/(n+1)
    next_term=term/281
    assert next_term>=0
    return ERF_FACTOR*I.make(partial,partial+next_term)

def erf(x):
    # erf is increasing on the real line.
    x=I.make(x)
    return I(erf_point(x.lo).lo,erf_point(x.hi).hi)

def exp_neg(x):
    # All arguments in [0,1]; alternating exponential series.
    x=Q(x); assert 0<=x<=1
    a=Q(1); v=Q(0)
    for n in range(100):
        v+=a; a*= -x/(n+1)
    return I.make(v,v+a)

def ln2():
    # ln(2)=2 atanh(1/3). Positive tail bounded by geometric series.
    x=Q(1,3); n=100
    s=2*sum((x**(2*k+1)/Q(2*k+1) for k in range(n)),Q(0))
    tail=2*x**(2*n+1)/((2*n+1)*(1-x*x))
    return I.make(s,s+tail)

def exp_minus_interval(x):
    return I(exp_neg(x.hi).lo,exp_neg(x.lo).hi)

# Affine expressions in p0,...,p6, with p7 eliminated exactly by normalization.
@dataclass(frozen=True)
class Aff:
    v: tuple
    @staticmethod
    def const(a): return Aff((Q(a),)+(Q(0),)*7)
    def __add__(self,b):
        if not isinstance(b,Aff): b=Aff.const(b)
        return Aff(tuple(x+y for x,y in zip(self.v,b.v)))
    __radd__=__add__
    def __neg__(self): return Aff(tuple(-x for x in self.v))
    def __sub__(self,b): return self+-b if isinstance(b,Aff) else self+(-Q(b))
    def __rsub__(self,b): return -self+b
    def eval(self,p):
        return sum((coef*z for coef,z in zip(self.v[1:],p)),I.make(self.v[0]))

mu=Q("0.236061950059453")
r=I.make(2*mu).sqrt()
# Deliberately rational bracket for spacing. Proof uses monotonicity, not erfinv.
s=I.make("0.83493621613290169","0.83493621613290170")
target=(erf(r)-1)/2
assert erf(r-I.make(s.lo)).lo>target.hi
assert erf(r-I.make(s.hi)).hi<target.lo
# erf at endpoints is exactly +/-1 at infinity.
cdf=[I.make(-1)]+[erf(j*s-r) for j in range(-3,4)]+[I.make(1)]
p_int=[(cdf[j+1]-cdf[j])/2 for j in range(8)]
assert all(t.lo>0 for t in p_int)
p=[Aff((Q(0),)+tuple(Q(int(i==j)) for i in range(7))) for j in range(7)]
p.append(1-sum(p))
q=p[::-1]
Z=Aff.const(0)
A=[[Z for _ in range(8)] for _ in range(8)]
B=[[Z for _ in range(8)] for _ in range(8)]
A[4][1],A[4][2],A[4][3]=map(Aff.const,[".000259",".003429",".002377"])
A[5][2],A[5][3]=map(Aff.const,[".003887",".004528"])
A[6][0],A[6][1],A[6][2]=p[0],p[1]-A[4][1],Aff.const(".001097")
A[7][3]=Aff.const(".000135")
for b in range(8): A[b][b]=p[b]-sum(A[g][b] for g in range(8) if g!=b)
row=[sum(a) for a in A]
B[2][2],B[3][3]=row[2],row[3]
B[4][1],B[4][2],B[4][4]=Aff.const(".04702"),Aff.const(".13369"),q[4]
B[4][3]=row[4]-sum(B[4])
B[6][0],B[6][1],B[6][6]=q[0],q[1]-B[4][1],q[6]
B[6][2]=row[6]-sum(B[6])
B[7][7],B[7][3]=q[7],row[7]-q[7]
for b in (2,3,5): B[5][b]=q[b]-sum(B[g][b] for g in range(8) if g!=5)
# All identities checked as affine coefficient identities over Q.
assert sum(p)==sum(q)==Aff.const(1)
for b in range(8):
    assert sum(A[g][b] for g in range(8))==p[b]
    assert sum(B[g][b] for g in range(8))==q[b]
for g in range(8): assert sum(A[g])==sum(B[g])
ai=[[a.eval(p_int[:7]) for a in line] for line in A]
bi=[[b.eval(p_int[:7]) for b in line] for line in B]
assert all(z.lo>=0 for M in (ai,bi) for line in M for z in line)
F=sum((ai[g][b]*bi[g][b]).sqrt() for g in range(8) for b in range(8))
G=sum(ai[g][g] for g in range(8))
need=2*exp_neg(mu)-1
assert F.lo>need.hi
# Prove H_min <= -log2(G) < h_bound < archived h, avoiding log evaluation.
h_bound=Q("0.023097")
reported=Q("0.0253775585436198")
if len(sys.argv)>1:
    with zipfile.ZipFile(sys.argv[1]) as z:
        names=[n for n in z.namelist() if n.endswith("/Hmin_bpks_8bins.csv")]
        assert len(names)==1
        rows=list(csv.reader(z.read(names[0]).decode().splitlines()))
    idx=[Q(x.strip()) for x in rows[0]].index(mu)
    assert Q(rows[1][idx].strip())==reported
threshold=exp_minus_interval(h_bound*ln2())
reported_guess=exp_minus_interval(reported*ln2())
assert G.lo>threshold.hi
assert h_bound<reported
assert G.lo>reported_guess.hi

def fmt(x,k=15,upper=False):
    scale=10**k; v=x*scale
    n=-((-v.numerator)//v.denominator) if upper else v.numerator//v.denominator
    sign="-" if n<0 else ""; n=abs(n)
    return f"{sign}{n//scale}.{n%scale:0{k}d}"
def show(name,x):
    print(f"{name}: [{fmt(x.lo)}, {fmt(x.hi,upper=True)}]")
show("spacing",s)
show("F",F); show("F_required",need); show("F_margin",F-need)
show("G",G); show("2^(-0.023097)",threshold); show("2^(-H_archive)",reported_guess)
show("G_minus_target_threshold",G-threshold)
show("G_minus_archive_threshold",G-reported_guess)
print("G > 2^(-0.023097) (strict rational interval separation): PASS")
print("Exact symbolic normalization and marginals: PASS")
print("All entries nonnegative by rational interval arithmetic: PASS")
print("H_min < 0.023097 bits < 0.0253775585436198 bits: PASS")
