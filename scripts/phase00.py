import sympy as s, numpy as np
from scipy.optimize import root, least_squares
from itertools import combinations,product
from fractions import Fraction as F
# weights relative all aligned. x_e=exp(2 beta K_e)
edges=[(0,1),(0,2),(0,3),(1,2),(1,4),(2,4)]
X=s.symbols('a b c d e f')
w=[[] for i in range(5)]
for z in product([0,1],repeat=5):
 w[sum(z[:4])].append(s.prod(t for t,(i,j) in zip(X,edges) if z[i]!=z[j]))
q=s.Rational(101612868540609,10**14)
G=s.Matrix([sum(v**u for v in w[k])-s.binomial(4,k)*q**(u*(k%2))*sum(v**u for v in w[0]) for u in [1,2] for k in [1,2]])
assert w[0]==w[4][::-1] and sorted(map(str,w[1]))==sorted(map(str,w[3]))
G=G.subs({X[1]:s.Rational(119635326663590,10**14),X[5]:s.Rational(136413234155432,10**14)})
T=[X[i] for i in [0,2,3,4]]
p=s.nsolve(G,T,[1.0587991323324333, .69868451887464, 1.1472143423587937, 1.315417717686582],prec=65,maxsteps=200)
print(p)
P={a:s.Rational(round(b*10**24),10**24) for a,b in zip(T,p)}
J=G.jacobian(T);R=J.subs(P).inv()
r=s.Rational(1,10**14)
d=max(abs(x) for x in R*G.subs(P))
# nonnegative monomial majorant on positive box
def bound(f):
 return sum(abs(v)*s.prod((P[a]+r)**k for a,k in zip(T,m)) for m,v in s.Poly(f,*T).terms())
b=max(sum(bound(s.diff(J[i,j],a)) for a in T for j in range(4)) for i in range(4))
c=max(sum(abs(R[i,j]) for j in range(4)) for i in range(4))*b*r
print(P,float(d),float(c),float(b),float(max(sum(abs(R[i,j]) for j in range(4)) for i in range(4))))
assert min(P.values())>r and d+c*r<r
# direct 32-state field check
v=np.array(list(product([1,-1],repeat=5)))
K=np.log([float(t.subs(P)) for t in [X[0],s.Rational(119635326663590,10**14),X[2],X[3],X[4],s.Rational(136413234155432,10**14)]])/2
E=sum(l*v[:,i]*v[:,j] for (i,j),l in zip(edges,K))
M=v[:,:4].sum(1)
for u in [1,2,3]:
 def curve(H):
  W=np.exp(-u*H+np.linspace(-2,2,401)[:,None]*M)
  return W@M/W.sum(1)/4
 print(u,max(abs(curve(E)-curve(np.prod(v[:,:4],1)*np.log(float(q))/2))))
# hidden-free attack all 6 edges
A=np.array([v[::2,i]*v[::2,j] for i,j in combinations(range(4),2)]).T
C=np.stack([M[::2]==i for i in [2,0]]).astype(float)
def err(k):
 e=(1-A)@k
 return np.concatenate([(C@np.exp(u*e))/[4,6]-[float(q)**u,1] for u in [1,2]])
rng=np.random.default_rng(9)
print(min(np.linalg.norm(least_squares(err,x,max_nfev=500).fun) for x in rng.normal(0,.25,(64,6))))
