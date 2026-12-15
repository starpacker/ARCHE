import numpy as np
rng=np.random.default_rng(1206)
def one(H,C,e):
 # 3-channel cyclic routing, exact same held input
 n=30000
 level=rng.integers(0,int(H*44000)+1,n)/44000.
 vals=np.stack([np.zeros(n),np.full(n,H),level])
 out=[]
 for chan in range(3):
  a=rng.uniform(-.01,.01,(4,n))
  a[0]+=(chan-1)*1.e-6
  gain=rng.uniform(-.03,.03,(4,n))
  K=rng.uniform(-C,C,n)
  y=vals.copy()
  y[2]+=rng.choice([-1,1],n)*1e-6
  def f(t,v):
   return sum((a[j]+gain[j]*v)*(t/6)**j for j in range(4))+v+.5*K*v*v+rng.choice([-1,1],n)*e
  B=np.zeros_like(vals)
  for i in range(1,4):
   idx=(i-1+chan)%3;j=i+3
   w=(10-i*i)/(j*j-i*i)
   B[idx]=sum((f(t,y[idx])+f(-t,y[idx]))*w0/2 for t,w0 in [(i,1-w),(j,w)])
  assert np.min((B[1]-B[0])/H)>.9
  out.append(H*(B[2]-B[0])/(B[1]-B[0]))
 out=np.array(out)
 print('det',H,abs(out-level).max())
 out[2]+=0.003
 if H<1:
  out+=rng.normal(size=out.shape)*2e-6
  print('failed',np.count_nonzero(np.rint(np.median(out,axis=0)*44000)!=np.rint(level*44000)))
 else:
  out+=rng.normal(size=out.shape)*1e-5/np.sqrt(128)
  print("scan wrong",np.count_nonzero(np.rint(np.median(out,axis=0)*44000)!=np.rint(level*44000)))
one(.0012,.05,2e-9)
one(1,.00001,.000001)
from scipy.special import comb
l=.31;q=np.exp(.016);z=.0001;x=-np.log(z)/2
N=44000;M=40000;h=x/M;T=np.log(1200);n=80000000
k=2.01;c=.8
def bound(p,r,G):
 a=p/z-4*l*np.exp(2*l)*p
 b=r/z+(4*k*l+1)*np.exp(2*k*l)*r
 d=4*l+(1+c*k)*2*l*np.exp(2*l)/q+c*2*k*l*np.exp(2*k*l)/q**1.99
 return (np.log(q)+np.minimum((1+c*k)*(a/q-1),(1+c*1.99)*(a/q-1))-c*(b/q**1.99-1)-4*(G+z*np.expm1(2*l)))/d
def rad(u):
 return np.sqrt(2*z*np.exp(2*u*l+.01)/(1-u*l)*T/(N*n))
def prob(X,u,pos):
 j=np.arange(5)
 w=np.tanh(.008*u) if pos else np.tanh(u*np.arctanh(np.sqrt(np.tanh(.008))))**2
 P=np.exp(-2*np.asarray(X)[...,None]*j)*comb(4,j)*(1-w*(-1.)**j)
 return P/P.sum(-1,keepdims=True)
def obs(p,n):
 return rng.multinomial(N//4*n,p)@np.arange(5)/(N*n)
rng=np.random.default_rng(12062)
s=4e-9;g=.000055;G=-np.log1p(-np.tanh(.008)*np.tanh(x)**4)/4
for u,pos in [(1.99,True),(2.01,False)]:
 I=prob(h*np.arange(M),1,pos)
 p,r=[prob(x,i,pos) for i in (1,u)]
 P,Q=p@np.arange(5)/4,r@np.arange(5)/4
 print('min',bound(P-2*(rad(1)+s),Q+2*(rad(k)+s),G+2*h+2*(T/N+g)))
 vals=[]
 for it in range(500):
  A,B=obs(p,n),obs(r,n)
  C=np.log(np.cosh(x))-x+2*h*obs(I,1).sum()
  sign=1 if pos else -1
  vals.append([abs(A-P)<=rad(1) and abs(B-Q)<=rad(k) and -T/N<=C-G<=2*h+T/N,bound(A-rad(1)-(1+sign)*s,B+rad(k)+(1+sign)*s,C+T/N+(1+sign)*g)])
 a,d=np.array(vals).T
 print(pos,a.mean(),(d>0).mean(),np.quantile(d,[.01,.5]))
