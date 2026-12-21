"""Numerical falsification for prefix factorizations. No random sampling, no external writes."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[k] = "1"
import sys
from math import log, ceil, pi, sqrt

import numpy as np

tol = 5e-10
worst = {}
mutations = {}


def check(tag, lhs, rhs, le=False):
    err = np.asarray(lhs)-np.asarray(rhs)
    value = float(max(0, np.max(err)) if le else np.max(np.abs(err)))
    if not np.isfinite(err).all() or value > tol:
        raise ArithmeticError((tag, value))
    worst[tag] = max(value, worst.get(tag, 0))


def reject(tag, bad, target):
    try:
        check("negative", bad, target)
    except ArithmeticError:
        mutations[tag] = float(np.max(np.abs(bad-target)))
    else:
        raise RuntimeError("mutation not rejected: "+tag)


def rn(A):
    return np.einsum("ij,ij->i", A, A)


def cn(A):
    return np.einsum("ij,ij->j", A, A)


def cost(L, R):
    return sqrt(rn(L).max()*cn(R).max())


def factors(n):
    H = 2*n+1
    i = np.arange(1., n+1)
    th = pi*(2*i-1)/H
    s = 1/(2*np.sin(th/2))
    U = (2/sqrt(H))*np.sin(np.outer(i, th))
    V = (2/sqrt(H))*np.cos(np.outer(i-.5, th))
    L, R = U*np.sqrt(s), (V*np.sqrt(s)).T
    a, b, mu = rn(L), cn(R), s.mean()
    T = np.tri(n)
    check("U", U.T@U, np.eye(n))
    check("V", V.T@V, np.eye(n))
    check("T", L@R, T)
    check("singular_values", np.linalg.svd(T, compute_uv=False), s)
    check("reflection", b, a[::-1])
    check("mean", b.mean(), mu)
    ca = 1/np.sin((2*i-.5)*pi/H)
    cb = 1/np.sin((2*i-1.5)*pi/H)
    check("half_sum", (a+b)*.5, (1-1/H)*mu+(1+ca)/(2*H))
    check("difference", np.diff(a, prepend=0), (ca+cb)/H)
    check("slope", 2/H, np.diff(a, prepend=0), le=True)
    check("variance", (n**2-1)/(3*H**2), np.var(b), le=True)
    v = b/np.linalg.norm(b)
    check("dual_witness", np.sum((U@V.T)*T*v), np.linalg.norm(b))
    if n == 2:
        check("2x2 lower witness", np.sqrt((b*b).mean()), 2/sqrt(3), le=True)
        reject("wrong angle phase", (2/sqrt(H))*np.cos(np.outer(i, th)), V)
        reject("wrong derivative sign", np.diff(a, prepend=0), (ca-cb)/H)
    return L, R, a, b, float(mu)


def main_check(n, m, lower):
    L, R, a, b, mu = factors(n+2*m)
    sl = slice(m, m+n)
    L, R, a, b = L[sl], R[:, sl], a[sl], b[sl]
    T = np.tri(n)
    W = mu+1/(4*m)
    check("trim_sum", (a+b)/2, W, le=True)
    check("trim_diff", np.diff(a, prepend=a[0]), 1/m, le=True)
    # Reconstruct the rectangle comparison using exactly one square root per increment.
    d = np.sqrt(a/mu)
    A = L/d[:, None]
    B = R*d
    check("scaled_diag", A@B, T*d/d[:, None])
    check("scaled_cost", cost(A,B), W, le=True)
    gap = np.diff(d)
    r = np.arange(n-1)
    idx = np.arange(n)[:, None]
    C = (idx > r) * np.sqrt(gap)/d[:, None]
    E = ((idx <= r) * np.sqrt(gap)).T
    check("rectangle_product", A@B+C@E, T)
    check("rectangle_cost", cost(C,E), (d[-1]-d[0])/d[0], le=True)
    check("cost_sandwich", lower, cost(A,B)+cost(C,E), le=True)
    if n==7 and m==1:
        reject("dropped diagonal correction", A@B+C*d[:,None]@E, T)
        reject("off-by-one rectangle", A@B+C@((idx < r)*np.sqrt(gap)).T, T)
    # Verify the stronger direct sum claim without subadditivity.
    h = (a-b)/2
    d = 1+h/(2*W)
    A, B = L/d[:,None], R*d
    check("left_slack", rn(A), W-h*h/(4*W*d*d), le=True)
    check("right_slack", cn(B), W-h*h/(2*W), le=True)
    pairs = []
    for sign in (1,-1):
        x = np.maximum(sign*h,0)
        q = x/(4+x)
        points = np.unique(np.r_[0., q, 1.])
        weights = np.sqrt(np.diff(points))
        s = points[:-1]
        ind = (s < q[:,None])
        left = ind if sign==1 else ~ind
        right = ~ind if sign==1 else ind
        scale = (4+x)/np.sqrt(8*W)
        P = left * weights * (scale/d)[:,None]
        Q = (right * weights * scale[:,None]).T
        pairs.append((P,Q))
    P, Q = pairs[0]
    X, Y = pairs[1]
    if n==7 and m==1:
        reject("wrong sign in negative coordinates", A@B+P@Q-X@Y, T)
    Lnew, Rnew = np.hstack((A,P,X)), np.vstack((B,Q,Y))
    check("strong_product", Lnew@Rnew,T)
    if m == 1:
        J0, C0 = np.linalg.qr(Rnew[:,::-1], mode="reduced")
        J, Clower = J0[:,::-1], C0[::-1,::-1]
        Llower = Lnew@J
        check("compressed_product", Llower@Clower, T)
        check("compressed_triangular_left", np.triu(Llower,1), 0.)
        check("compressed_triangular_right", np.triu(Clower,1), 0.)
        check("compressed_left", rn(Llower), rn(Lnew), le=True)
        check("compressed_right", cn(Clower), cn(Rnew))
    check("strong_left", rn(Lnew), W+24/W, le=True)
    check("strong_right", cn(Rnew), W+6/W, le=True)
    check("strong_sandwich",lower,cost(Lnew,Rnew), le=True)
    check("strong_mean_sandwich",lower,np.sqrt(rn(Lnew).mean()*cn(Rnew).max()),le=True)


print("python", sys.version.split()[0], "numpy", np.__version__, "tolerance", tol)
ns = list(range(1,65))+[97,129,257]
count = 0
for n in ns:
    _,_,_,b,mu = factors(n)
    lower = float(np.sqrt(np.mean(b*b)))
    if n==1:
        check("scalar",lower,1.)
    if n==2:
        corr = (3-sqrt(5))/2
        R0 = np.array([[1.,corr],[0.,sqrt(1-corr*corr)]])
        L0 = np.tri(2)@np.linalg.inv(R0)
        check("2x2 feasible mean",lower,np.sqrt(rn(L0).mean()*cn(R0).max()),le=True)
    ms = {1, max(1,ceil(log(n))), ceil(n/7)}
    if n>=2:
        ms.add(ceil(n/sqrt(log(n))))
    if n<=10:
        ms.add(2*n)
    for m in sorted(ms):
        main_check(n,m,lower)
        count+=1
print("untrimmed sizes",len(ns),"trimmed pairs",count,"checks",len(worst))
print("largest residuals", sorted(worst.items(), key=lambda t: -t[1])[:8])
print("rejected mutations", mutations)
if len(mutations)!=5:
    raise RuntimeError("missing negative controls")
# Check (1) directly using the singular values only. This is not a proof.
constant = (np.euler_gamma+log(16/pi))/pi
for n in (64,1024,16384,262144,1048576):
    total = 0.
    for offset in range(0,n,65536):
        x = (np.arange(offset,min(offset+65536,n))+.5)*pi/(2*n+1)
        total += float(np.sum(.5/np.sin(x)))
    delta = total/n-log(n)/pi-constant
    print("n",n,"mu-analytic",f"{delta:.10g}","normalized_by_log_n/n",f"{n*delta/log(n):.7f}")
