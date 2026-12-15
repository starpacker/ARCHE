import itertools
import mpmath as mp
mp.mp.dps = 55
S = list(itertools.product((-1,1),repeat=5))
def solve(es):
    e=mp.mpf(es)
    def energy(z,p):
        i,j,k,l,y=z
        a,c,h,d=p
        return (e*a*(i*(j+k-2*l)+mp.sqrt(3)*y*(j+k))
                +e**2*(c*(j*k-i*j)+h*y*j)+e**3*d*i*j)
    def curve(u,p):
        w=[mp.exp(-u*energy(z,p)) for z in S]
        w=[v/sum(w) for v in w]
        P=sum(v*(sum(z[:4])**2-4)/2 for v,z in zip(w,S))
        Q=sum(v*mp.fprod(z[:4]) for v,z in zip(w,S))
        return P,Q
    def residual(a,c,h,d):
        out=[]
        for u in (1,2):
            P,Q=curve(u,(a,c,h,d))
            out.extend([P/(u*e**3),(Q+mp.tanh(u*e**3))/(u*e**3)])
        return tuple(out)
    a=mp.root(mp.mpf(1)/16,3)
    p=mp.findroot(residual,(a,3/(4*a),-3/(4*a*mp.sqrt(3)),1))
    def g(u,t):
        P,Q=curve(u,p)
        return -mp.log(1+P*t+Q*t*t)/(4*u*e**3)
    def B(u):
        r=mp.mpf(1)/3
        return (g(u,2*r)-2*g(u,r))/(2*r*r)
    def direct(u):
        r=mp.mpf(1)/3
        f=lambda t:-mp.log(1-mp.tanh(u*e**3)*t*t)/(4*u*e**3)
        return (f(2*r)-2*f(r))/(2*r*r)
    def flip(z,k):
        return z[:k]+(-z[k],)+z[k+1:]
    L=max(abs(energy(z,p)-energy(flip(z,k),p))/2
          for z in S for k in range(5))
    print(es,*(mp.nstr(x,13) for x in
          [*p,max(map(abs,residual(*p))),L,B(1),B(2),B(3),direct(3)]))
for es in ('0.01','0.05','0.10','0.20','0.30'):
    solve(es)
