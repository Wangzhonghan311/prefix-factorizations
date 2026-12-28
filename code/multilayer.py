"""Independent small finite cases with deliberately chosen padding. NumPy only."""
import numpy as np

def verify(n, m):
    N = n + 2*m
    T = np.tri(N)
    gram = T.T @ T
    eig, V = np.linalg.eigh(gram)
    B = (V * np.sqrt(eig)) @ V.T
    inv = (V / np.sqrt(eig)) @ V.T
    root = (V * eig**.25) @ V.T
    invroot = (V / eig**.25) @ V.T
    b = B.diagonal()
    d = np.sqrt(b[np.clip(np.arange(N), m, N-1-m)])
    full = (T*d) @ invroot
    L, R = full[m:m+n], (root/d)[:,m:m+n]
    baseline = (d*d) @ b/n
    delta = -.5*np.sum((d[:,None]-d)**2 * inv * gram)/n
    trace = np.sum(full**2)/n
    Qrev, Urev = np.linalg.qr(R[:,::-1])
    Ltri = L @ Qrev[:,::-1]
    Rtri = Urev[::-1,::-1]
    errors = [np.max(abs(L@R-np.tri(n))), np.max(abs(np.linalg.norm(R,axis=0)-1)),
              abs(trace-baseline-delta),np.max(abs(Ltri@Rtri-np.tri(n))),
              np.max(abs(np.triu(Ltri,1))),np.max(abs(np.triu(Rtri,1))),
              np.max(abs(np.linalg.norm(Rtri,axis=0)-1)),
              np.max(np.linalg.norm(Ltri,axis=1)-np.linalg.norm(L,axis=1))]
    assert max(errors)<1.e-8
    assert abs(trace-baseline+delta)>1.e-4 # negative control: flip the sign
    print(f'n={n} m={m} N={N} correction/n={delta:.8g} worst_residual={max(errors):.4g} wrong_sign_error={abs(trace-baseline+delta):.5g}')

for n,m in [(15,2),(32,5),(63,9),(128,23),(257,37)]:
    verify(n,m)
