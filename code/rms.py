"""Numerical checks only, not the proof. Source SVD: prefix-factorizations v1.0.0."""
import numpy as np
from math import log, ceil, pi
def check(n, m):
    N=n+2*m
    H=2*N+1
    k=np.arange(1,N+1,dtype=float)
    t=(2*k-1)*np.pi/H
    i=np.arange(1,N+1,dtype=float)
    V=2/np.sqrt(H)*np.cos((i[:,None]-.5)*t)
    s=1/(2*np.sin(t/2))
    b=(V*V)@s
    a=b[::-1]
    diff=a-np.r_[0,a[:-1]]
    formula=(1/np.sin((2*i-.5)*np.pi/H)+1/np.sin((2*i-1.5)*np.pi/H))/H
    assert np.max(np.abs(diff-formula))<1e-9
    bi=(V/s)@V.T
    d=np.abs(i[:,None]-i); z=i[:,None]+i-1
    mask=d>0
    f=lambda r: (1/np.sin((r+.5)*np.pi/H)-1/np.sin((r-.5)*np.pi/H))/H
    ker=f(d)+f(z)
    assert np.max(np.abs(ker[mask]-bi[mask]))<1e-9
    T=np.tril(np.ones((N,N)))
    B2=N+1-np.maximum(i[:,None],i)
    normD=np.sqrt(np.clip(b,b[N-m-1],b[m]))
    # Trace identity check; cost from factor itself.
    L=(T*normD)@(V/np.sqrt(s))
    cost=np.linalg.norm(L,'fro')**2/n
    baseline=np.sum(normD**2*b)/n
    energy=-.5*np.sum((normD[:,None]-normD)**2*bi*B2)/n
    assert abs(cost-baseline-energy)<1e-8
    R=np.sqrt(s)[:,None]*V.T/normD
    if N<=256:  # n=32,64,128 in this schedule
        assert np.max(np.abs((L@R)-T))<1e-9
        assert np.max(np.abs(np.linalg.norm(R[:,m:m+n],axis=0)-1))<1e-9
    return np.var(b), energy, cost-np.mean(s)**2, np.linalg.norm(L[m:m+n,:],'fro')**2/n-np.mean(s)**2
print("n,padding,var(b_N),commutator/n,full_cost-mu_N^2,central_cost-mu_N^2")
for n in [32,64,128,256,512,1024,2048]:
    m=max(1,ceil(n/(log(n)**4)))
    print(n,m,*[f"{v:.10f}" for v in check(n,m)])
# Large sizes use only the diagonal recurrence and clipped trace baseline.
# No large dense products or commutator sums are evaluated here.
def profile(N, m):
    H=2*N+1
    i=np.arange(1,N+1,dtype=float)
    a=np.cumsum((1/np.sin((2*i-.5)*pi/H)+1/np.sin((2*i-1.5)*pi/H))/H)
    b=a[::-1]
    d=np.sqrt(np.clip(b,b[N-m-1],b[m]))
    return b,d
print("N,m,var(b_N),clipped_trace_over_N_minus_mu_N_squared,var_formula_abs_error")
for N in [10000,100000,1000000,10000000]:
    m=max(1,ceil(N/(log(N)**4)))
    b,d=profile(N,m)
    variance = np.var(b)
    mean = np.mean(b)
    err = abs(variance - ((N+1)/2 - mean**2)/(2*N+1))
    assert err < 1e-8
    print(N,m,f"{variance:.12f}",f"{np.mean(d*d*b)-mean**2:.12f}",f"{err:.3g}")
