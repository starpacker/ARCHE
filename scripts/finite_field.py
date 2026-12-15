import numpy as np
b=.31;q=np.exp(.016);a=np.exp(-2*b)/q;c=(a-1-np.log(a))/(1-a)**2
den=4*b+(1+2*c)/q*2*b*np.exp(2*b)+c/q**2*4*b*np.exp(4*b)
def test(p,r,G,z):
 lo=p/z-4*b*np.exp(2*b)*p
 hi=r/z+(8*b+1)*np.exp(4*b)*r
 return (np.log(q)+(1+2*c)*(lo/q-1)-c*(hi/q**2-1)-4*(G+z*np.expm1(2*b)))/den
for z in [1e-4,2e-4,5e-5]:
 x=-np.log(z)/2;m=np.tanh(x);G=-np.log1p(-np.tanh(.008)*m**4)/4
 def flip(u):
  v=np.tanh(.008*u)
  return (1-m+v*m**3*(1-m*m)/(1-v*m**4))/2
 p,r=flip(1),flip(2)
 print(z,x,p,r,G,test(p,r,G,z),test(p-5e-8,r+5e-8,G+.0002,z))
z=.0001;x=-np.log(z)/2;m=np.tanh(x)
rng=np.random.default_rng(305)
for n in [10**11,10**12,5*10**12]:
 for target in [True,False]:
  v=np.tanh(.008)
  def f(w):return (1-m+w*m**3*(1-m*m)/(1-w*m**4))/2
  p=f(v);r=f(np.tanh(.016) if target else 4*v/(1+v)**2)
  G=-np.log1p(-v*m**4)/4
  h=(x-np.log(np.cosh(x))+G)/(2*x)
  draws=rng.binomial(n,[p,r,h],size=(10000,3))/n
  t=np.log(600)/n
  d=np.sqrt(2*draws*t+7*t*t/3)+5*t/3
  ok=(abs(draws-[p,r,h])<=d).all(1)
  d+=np.array([1e-8,1e-8,5e-6])
  l=test(draws[:,0]-d[:,0],draws[:,1]+d[:,1],2*x*(draws[:,2]+d[:,2])-x+np.log(np.cosh(x)),z)
  print(n,target,ok.mean(),(l>0).mean(),np.quantile(l,[.01,.5]))
