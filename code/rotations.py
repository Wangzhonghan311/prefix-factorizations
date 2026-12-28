"""Check exact identities numerically, plus error decomposition.
Asymptotic proof scales are intentionally enormous; this is not an extrapolation.
"""
import numpy as np
from scipy.linalg import expm, eigvalsh
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from math import pi
def inputs(N,M,L):
    H=2*N+1
    k=np.arange(1,N+1)
    theta=(2*k-1)*pi/H
    sig=1/(2*np.sin(theta/2))
    mu=sig.mean()
    d=np.arange(1,M+1,2)
    c=-2*sig[(d-1)//2]/H  # exact finite weights, odd d only
    # Build f_M^2 by convolution in Laurent basis.
    cLaurent=np.zeros(2*M+1)
    cLaurent[M+d]=c/2;cLaurent[M-d]=c/2
    square=np.convolve(cLaurent,cLaurent)
    c0=square[2*M]
    s=np.arange(2,2*M+1,2)
    beta=2*square[2*M+s]
    assert abs(c0-(c*c).sum()/2)<1e-13
    q=2*sig/H
    assert abs(c0 - (N*(N+1)/H**2 - (q[len(d):]**2).sum()/2)) < 1e-13
    g=-beta/(2*mu);G=g.sum()
    assert abs(G-(c0-c.sum()**2)/(2*mu))<1e-13
    assert L>M+1
    muB=2/H*sig[L-1:].sum()
    t=(-c)/2/muB;t[0]+=G/(2*muB)
    # low block acts on 1..M+1, high on L..N.
    lowdiag=-H*g/(4*np.sqrt(sig[s//2]*sig[s//2-1]))
    Klo=diags([lowdiag,lowdiag],[-1,1],shape=(M+1,M+1),format='csr')
    Khi=diags(list(t)+list(t),list(-d)+list(d),shape=(N-L+1,N-L+1),format='csr')
    return H,k,theta,sig,mu,d,c,c0,s,beta,g,G,muB,t,Klo,Khi
def check(N,M,L,full=False):
    H,k,theta,sig,mu,d,c,c0,s,beta,g,G,muB,t,Klo,Khi=inputs(N,M,L)
    # Confirm A's signed polar representation and exp(K)+/- S PSD.
    if full:
        i=np.arange(1,N+1); U=2/np.sqrt(H)*np.sin(i[:,None]*theta)
        A=(i[:,None]+i>=N+1).astype(float)
        signs=(-1.0)**(k-1)
        assert np.max(abs((U*(sig*signs))@U.T-A))<1e-10
        K=np.zeros((N,N));K[:M+1,:M+1]=Klo.toarray();K[L-1:,L-1:]=Khi.toarray()
        assert np.max(abs(K*(signs[:,None]+signs)))==0
        E=expm(K)
        half=expm(K/2)
        assert np.max(abs((half*signs)@half-np.diag(signs)))<1e-10
        for a in [-1,1]:
            assert eigvalsh(E+a*np.diag(signs))[0]>-1e-9
        C=U*np.sqrt(sig)
        X=C@E@C.T
        for a in [-1,1]:
            assert eigvalsh(X+a*A)[0]>-1e-8
    # Sample central rows; exact formula identities.
    # Dense runs inspect all rows. Larger runs include endpoints plus
    # both retained boundaries for a prescribed diagnostic padding width.
    m=max(1,int(np.ceil(N/np.log(N)**4)))
    sampled=np.rint(np.linspace(N*.03,N*.97,81)).astype(int)
    ids=np.arange(1,N+1) if full else np.unique(np.r_[1,m+1,sampled,N-m,N])
    alpha=2*pi*ids/H
    f=(c[:,None]*np.cos(d[:,None]*alpha)).sum(axis=0)
    f2=c0+(beta[:,None]*np.cos(s[:,None]*alpha)).sum(axis=0)
    assert np.max(abs(f*f-f2))<1e-11
    v=(2/np.sqrt(H))*np.sqrt(sig[:,None])*np.sin((k[:,None]-.5)*alpha)
    vlo=v[:M+1];vhi=v[L-1:]
    # exact low linear term:
    lowlin=(vlo*(Klo@vlo)).sum(0)
    assert np.max(abs(lowlin-((c0-f*f)/(2*mu)-G*np.cos(alpha))))<1e-10
    hiKv=Khi@vhi
    kap=(-f+G*np.cos(alpha))/muB
    hnorm2=(vhi*vhi).sum(0)
    hilin=(vhi*hiKv).sum(0);hiquad=(hiKv*hiKv).sum(0)
    eps=np.linalg.norm(hiKv-vhi*kap,axis=0)
    linear_err=np.max(abs(hilin-(-f+G*np.cos(alpha))))
    assert np.max(abs(hilin-kap*hnorm2)-np.sqrt(hnorm2)*eps)<=1e-10
    delta=hnorm2-muB
    residual=hiKv-vhi*kap
    assert np.max(abs(hilin-kap*muB-((vhi*residual).sum(0)+kap*delta)))<1e-9
    assert np.max(abs(hiquad-kap**2*muB-((residual*(hiKv+kap*vhi)).sum(0)+kap**2*delta)))<1e-9
    # Check the individual odd shifts, including the missing neighbors.
    shift_ratio=0.
    for step in d:
        shifted=np.zeros_like(vhi)
        shifted[step:]+=vhi[:-step]
        shifted[:-step]+=vhi[step:]
        norm=np.linalg.norm(shifted-2*np.cos(step*alpha)*vhi,axis=0)
        scale=(step/L)*np.sqrt(mu)+np.sqrt(step/L)
        shift_ratio=max(shift_ratio,float(norm.max()/scale))
    # Negative control. Dropping G*cos(alpha) leaves a visible first harmonic.
    assert np.max(abs(lowlin + (-f+G*np.cos(alpha)) + f2/(2*mu)
                      -(-f+c0/(2*mu)))) < 1e-10
    assert np.max(abs(lowlin - f + f2/(2*mu)
                      -(-f+c0/(2*mu)))) > 1e-4
    # separate exponential Taylor errors, cross terms absent
    loexp=expm_multiply(Klo,vlo);hiexp=expm_multiply(Khi,vhi)
    loremainder=(vlo*(loexp-vlo)).sum(0)-lowlin
    hiremainder=(vhi*(hiexp-vhi)).sum(0)-hilin-hiquad/2
    a_diag=(v*v).sum(0)
    Xdiag=a_diag+lowlin+loremainder+hilin+hiquad/2+hiremainder
    target=mu+c0/(2*mu)
    assert np.max(abs(Xdiag-target-((a_diag-mu-f)+(hilin-(-f+G*np.cos(alpha)))+(hiquad-f*f/mu)/2+loremainder+hiremainder)))<1e-9
    if full:
        assert np.max(abs(Xdiag-np.diag(X)[ids-1]))<1e-9
    print(f"N={N:7d} M={M:3d} L={L:5d} rows={len(ids)} full_PSD={full} shift_ratio={shift_ratio:.5g} c0={c0:.9f} max_profile_err={np.max(abs(a_diag-mu-f)):.6g} max_high_lin_err={linear_err:.6g} max_high_shift_err={eps.max():.6g} max_low_remainder={abs(loremainder).max():.6g} max_high_remainder={abs(hiremainder).max():.6g} sample_max_abs_deviation={np.max(abs(Xdiag-target)):.6g}",flush=True)
if __name__=='__main__':
    for N,M,L,full in [(64,3,12,True),(127,6,32,True),(128,7,32,True),(256,9,64,True),(1024,15,100,False),(4096,27,256,False),(16384,39,512,False),(65536,63,1024,False)]:
        check(N,M,L,full)
    print("All exact-identity floating-point replays passed.")
