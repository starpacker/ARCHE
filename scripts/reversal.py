"""Five nonnegative drive patterns. Development examples only, no confirmation data."""
import numpy as np
from math import log, sqrt

rng = np.random.default_rng(20261216)
k = np.arange(5)
A = (np.abs(k[:, None]-k) == 1) | (np.abs(k[:, None]-k) == 4)
H = np.ones((5,5))-2*A
lam = sqrt(5)-1
assert np.isclose(np.linalg.eigvalsh(H)[0], -lam)
def orbit(v):
    return np.array([np.roll(v,i) for i in k])/np.linalg.norm(v)
U = orbit([1.,2,1,0,0])
V = orbit(np.cos(2*np.pi*k/5))
assert np.allclose(V@H, -lam*V)
assert np.allclose(np.diag(U@H@U.T),0)
i,j = np.triu_indices(5)

def bridge_power(X,t):
    # Five terminals and ground. Solve internal Kirchhoff equations per bridge.
    out = np.zeros((5,5))
    for x in X:
        d = x/4
        W = np.array([np.maximum(d,0),np.maximum(-d,0)])
        W = np.column_stack((W,1-W.sum(axis=1)))
        assert W.min()>=0
        W *= 2
        B = np.eye(6,5)
        Z = np.linalg.solve(np.diag(W.sum(axis=1))+t*np.array([[1,-1],[-1,1]]),W@B)
        D = Z[:,None,:]-B[None,:,:]
        out += np.einsum('ij,ija,ijb->ab',W,D,D)+t*np.outer(Z[0]-Z[1],Z[0]-Z[1])
        if t==1: assert np.allclose(8*(Z[0]-Z[1]),x)
    return out

def report(name,Y,r,f):
    z = -(Y*H).sum(axis=(1,2))-25*r
    L = np.maximum(z,0)/(lam*(np.trace(Y,axis1=1,axis2=2)+5*r))
    hit = (L>0).sum()
    print(name,'simultaneous coverage',np.mean(abs(Y-G).max(axis=(1,2))<=r),
          'positive',hit,'/',len(Y),'median bound',np.median(L))
    assert np.mean(L<=f+1e-10)>.98

R = 2000
for f in [0.,.125]:
    X = np.vstack((sqrt(1-f)*U,sqrt(f)*V))
    G = X.T@X
    assert np.allclose(np.diag(G),1)
    assert G.min()>0 and np.isclose(-(G*H).sum()/lam/5,f)
    print('fraction',f,'first row',G[0])
    # Independent Ising replicas. Each spin couples to the same five input channels.
    m = np.tanh(np.arctanh(X))
    n = 1000000
    p = (1+m[:,i]*m[:,j])/2
    samples = (2*rng.binomial(n,p,size=(R,*p.shape))/n-1).sum(axis=1)
    Y = np.zeros((R,5,5))
    Y[:,i,j] = Y[:,j,i] = samples
    report('spin',Y,sqrt(20*log(3000)/n),f)
    # Only this equal-feed family has the following exact finite-difference factor.
    delta = .1
    C = 64*(1-delta**2/4)
    measured = C*(bridge_power(X,1+delta)-bridge_power(X,1-delta))/(2*delta)
    assert np.allclose(measured,G)
    noise = rng.normal(0,1e-5,(R,15))
    Y = np.zeros((R,5,5))
    Y[:,i,j] = Y[:,j,i] = measured[i,j]+C*noise/(sqrt(2)*delta)
    report('bridge',Y,C*1e-5/(sqrt(2)*delta)*sqrt(2*log(3000)),f)
