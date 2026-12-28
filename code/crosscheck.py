"""Numerical cross-checks for the prefix norm proof. Python 3 + numpy + scipy.
No inputs. Test cutoffs are for finite identities, not asymptotic performance.
"""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

def spectrum(n):
    return 0.5 / np.sin(np.pi * (np.arange(n) + 0.5) / (2*n+1))

def variance(n):
    # Use a generic eigensolver, without the trigonometric eigenvectors.
    gram = np.minimum.outer(np.arange(n, 0, -1.), np.arange(n, 0, -1.))
    lam, vectors = np.linalg.eigh(gram)
    b = (vectors**2) @ np.sqrt(lam)
    target = ((n+1)/2 - spectrum(n).mean()**2)/(2*n+1)
    return abs(b.var() - target)

def rotation(N,M,L,exact_weights=False):
    # Compute cosine coefficients by quadrature, without Laurent convolution.
    h = 2*N+1
    sig = spectrum(N)
    mu = sig.mean()
    d = np.arange(1,M+1,2)
    c = -2*sig[(d-1)//2]/h if exact_weights else -2/(np.pi*d)
    def profile(x):
        return c @ np.cos(np.outer(d,x))
    angles = np.pi*(np.arange(4*M+1)+.5)/(4*M+1)
    sq = profile(angles)**2
    const = sq.mean()
    j = np.arange(1,M+1)
    beta = 2*np.cos(np.outer(2*j,angles))@sq/len(sq)
    G = (const-c.sum()**2)/(2*mu)
    low = h*beta/(8*mu*np.sqrt(sig[j]*sig[j-1]))
    mass = 2*sig[L-1:].sum()/h
    high = (-c+G*(d==1))/(2*mass)
    upper = []
    for shift, weight in zip(d,high):
        line = np.zeros(N-shift)
        line[L-1:] = weight
        if shift == 1:
            line[:M] = low
        upper.append(line)
    tr = diags(upper,d,shape=(N,N),format='csr')
    K = tr+tr.T
    signs = (-1.)**np.arange(N)
    def columns(ids):
        x = 2*np.pi*ids/h
        v = 2*np.sqrt(sig[:,None]/h)*np.sin(np.outer(np.arange(N)+.5,x))
        y = expm_multiply(K*.5,v)
        target = (const-profile(x)**2)/(2*mu)-G*np.cos(x)
        actual = 2*low@(v[:M]*v[1:M+1])
        return y, np.max(abs(actual-target)), (y*y).sum(0)-mu-const/(2*mu)
    # Full products up to N=1024. Include both endpoints in the large sample.
    full = N<=1024
    m = int(np.ceil(N/np.log(N)**4))
    ids = np.arange(1,N+1) if full else np.unique(np.r_[1,m+1,N-m,N,np.rint(np.linspace(.03*N,.97*N,81)).astype(int)])
    y,err,dev = columns(ids)
    A = (ids[:,None]+ids>=N+1).astype(float)
    product = np.max(abs(y.T@(signs[:,None]*y)-A))
    assert max(product,err)<1e-8
    print(f'N={N} exact_weights={exact_weights} rows={len(ids)} max_product_error={product:.4g} low_error={err:.4g}')
    if full and exact_weights:
        # Crop the central block and reverse its columns as in (8).
        n = N-2*m
        center = y[:,m:N-m]
        right = signs[:,None]*center[:,::-1]
        assert np.max(abs(center.T @ right - np.tri(n))) < 1e-8
        assert abs(np.linalg.norm(center,axis=0).max()**2 -
                   np.linalg.norm(center,axis=0).max()*np.linalg.norm(right,axis=0).max()) < 1e-10
        # Omitting the reversal must fail. An even offset must also
        # violate the sign anticommutator.
        assert np.max(abs(center.T @ right[:,::-1] - np.tri(n))) > .9
        wrong = diags(np.ones(N-2),2,shape=(N,N))
        signs_matrix = diags(signs,0)
        assert np.max(abs((signs_matrix@wrong + wrong@signs_matrix).data)) == 2
    if not full:
        print(f'  test padding m={m}, deviations at m+1,N-m: {dev[ids==m+1][0]:.12f}, {dev[ids==N-m][0]:.12f}')
        interior = dev[(ids>m+1)&(ids<N-m)]
        print(f'  max signed on original 81 rows: {interior.max():.12f}')
        print(f'  max abs on all {len(ids)} rows: {abs(dev).max():.12f} at i={ids[abs(dev).argmax()]}')
if __name__ == '__main__':
    tests = list(range(1,65))+[127,128,255,256,511,512]
    worst = max((variance(n),n) for n in tests)
    print('variance: cases',len(tests),'worst error, n:',worst)
    assert worst[0]<1e-9
    for params in [(64,3,12),(127,6,32),(256,9,64),(513,16,96),(1024,15,100),(65536,63,1024)]:
        rotation(*params)
        rotation(*params,exact_weights=True)
