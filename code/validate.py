"""Symbolic adversarial checks plus an unoptimized, fixed-horizon comparison."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import sympy as sp, numpy as np, math, sys
from fractions import Fraction as F
from itertools import product
assert __debug__
print(sys.version.split()[0],sp.__version__,np.__version__)
W,h,x,y=sp.symbols('W h x y',real=True)
d=1+h/(2*W)
def equal(e,f):
    assert sp.cancel(e-f)==0
equal((W+h)/d**2,W-h**2/(4*W*d**2))
equal((W-h)*d**2,W-h**2*(3+h/W)/(4*W))
equal(1-(1+y/(2*W))/(1+x/(2*W)),(x-y)/(2*W*(1+x/(2*W))))
equal((4+x)*(4+y)/4*(x/(4+x)-y/(4+y)),x-y)
equal(48+2*x**2-16-(4+x)**2,(4-x)**2)
equal((W+h)/d**2+(48+2*h**2)/(8*W*d**2),W+6/(W*d**2))
equal((W-h)*d**2+(48+2*h**2)/(8*W),W+6/W-h**2*(2+h/W)/(4*W))
assert sp.cancel((W-h)*d**2-(W-h**2*(3-h/W)/(4*W)))!=0
print('Scaling and correction bounds: 7 identities PASS, wrong cubic sign rejected')
P=lambda t:max(t,F(0))
def q(v):return v/(4+v)
def plus(u,v):return (4+u)*(4+v)*P(q(u)-q(v))/4
cnt=0
for w in [F(1,8),F(1),F(5),F(123)]:
    for i,j in product(range(-16,17),repeat=2):
        a,b=w*i/16,w*j/16
        z=1+a/(2*w)
        cp=plus(P(a),P(b))
        cn=plus(P(-b),P(-a))
        assert (cp+cn)/(2*w*z)==int(i>=j)*(1-(1+b/(2*w))/z)
        assert (w+a+(48+2*a*a)/(8*w))/(z*z)<=w+24/w
        assert (w-a)*z*z+(48+2*a*a)/(8*w)<=w+6/w
        cnt+=1
assert plus(F(4),F(1))!=plus(F(1),F(4))
print(cnt,'exact signed tests PASS, switched arguments rejected')
def costs(L,R):
    z=(L**2).sum(axis=1); return np.sqrt(np.array([z.max(),z.mean()])*(R**2).sum(axis=0).max())
def nsr(n):
    c=np.r_[1.,np.cumprod(1-.5/np.arange(1,n))]
    j=np.arange(n)
    M=np.tri(n)*c[j[:,None]-j]
    assert np.max(abs(M@M-np.tri(n)))<1e-10
    R=M/np.linalg.norm(M,axis=0)
    L=np.linalg.solve(R.T,np.tri(n).T).T
    return costs(L,R)
def audit(n,strong):
    m=math.ceil(math.log(n) if strong else n/math.sqrt(math.log(n)))
    N=n+2*m; H=2*N+1
    i=np.arange(1.,N+1)
    theta=(2*i-1)*np.pi/H
    s=.5/np.sin(theta/2)
    left=2/np.sqrt(H)*np.sin(np.outer(i[m:-m],theta))*np.sqrt(s)
    right=(2/np.sqrt(H)*np.cos(np.outer(i[m:-m]-.5,theta))*np.sqrt(s)).T
    a=(left**2).sum(axis=1);b=(right**2).sum(axis=0)
    if strong:
        W=s.mean()+.25/m
        h=(a-b)/2;d=1+h/(2*W)
        ll=[left/d[:,None]];rr=[right*d]
        for sign in (1,-1):
            u=np.maximum(sign*h,0)
            v=u/(4+u); t=np.unique(np.r_[0.,v,1.])
            z=(4+u[:,None])*np.sqrt(np.diff(t)/(8*W))
            A=(t[:-1]<v[:,None])==(sign==1)
            ll.append(z*A/d[:,None]);rr.append((z*(~A)).T)
        L=np.hstack(ll);R=np.vstack(rr)
    else:
        d=np.sqrt(a/s.mean())
        A=left/d[:,None];B=right*d
        f=np.sqrt(np.linalg.norm(B,axis=0).max()/np.linalg.norm(A,axis=1).max())
        k=np.arange(n)[:,None]>np.arange(n-1)
        e=np.sqrt(np.diff(d)/d[1:])
        L=np.hstack((A*f,k*e*d[1:]/d[:,None]))
        R=np.vstack((B/f,((~k)*e).T))
    Q,C=np.linalg.qr(R[:,::-1],mode='reduced')
    J,C=Q[:,::-1],C[::-1,::-1]
    A=L@J
    errs=[np.max(abs(L@R-np.tri(n))),np.max(abs(A@C-np.tri(n))),np.max(abs(np.triu(A,1))),np.max(abs(R-J@C)),np.max(abs(np.triu(C,1))),np.max(abs((R**2).sum(0)-(C**2).sum(0))),np.max((A**2).sum(1)-(L**2).sum(1))]
    assert max(errs)<1e-9
    if n==16:assert np.max(abs(np.triu(L@Q,1)))>.01
    return costs(A,C),max(errs)
print('n NSR_max NSR_rms rect_QR_max rect_QR_rms rate_QR_max rate_QR_rms residual')
for n in (4,16,64,128,256,512,1024):
    x=nsr(n);a,ea=audit(n,False);b,eb=audit(n,True)
    print(n,*[f'{v:.10f}' for v in [*x,*a,*b]],f'{max(ea,eb):.2g}',flush=True)
