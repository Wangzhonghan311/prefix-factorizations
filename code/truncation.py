"""Finite checks of identities in the triangular truncation corollary."""
import numpy as np

rng = np.random.default_rng(20261221)
def cn(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)
def op(a):
    return np.linalg.norm(a, 2)
def compare(x,y):
    np.testing.assert_allclose(x,y,atol=2e-12,rtol=2e-12)
def realify(a):
    return np.hstack((a.real,a.imag))
def embed(a):
    return np.pad(a,((1,0),(0,1)))
count=0
for n in (2,3,4,5,8,16,31,64):
    t=np.tri(n)
    for _ in range(5):
        x,y=cn((n,n)),cn((n-1,n-1))
        compare(np.tril(x,-1),embed(np.tril(x[1:,:-1])))
        compare(np.tril(embed(y),-1),embed(np.tril(y)))
        compare(op(embed(y)),op(y))
        if op(x[1:,:-1])>op(x)+1e-11: raise ValueError('compression')
        # Orthogonal changes of coordinates make a real factorization complex.
        q=np.linalg.qr(cn((n,n)))[0]
        u,v=t@q,q
        compare(realify(u)@realify(v).T,t)
        for z in (u,v):
            compare(np.linalg.norm(realify(z),axis=1),np.linalg.norm(z,axis=1))
        count+=1
    if np.array_equal(np.tril(np.eye(n),-1),np.tril(np.eye(n))):
        raise ValueError('diagonal mutation not detected')
    if np.allclose(u@v.T,t):
        raise ValueError('conjugation mutation not detected')
print(count,'complex cases PASS. Diagonal and conjugation errors detected.')
