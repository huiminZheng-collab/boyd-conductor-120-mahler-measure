"""Conductor 120. Independent target, walk and band calculations.
Requires python-flint, mpmath. Run python -B boyd6_spectrum_retry.py.
The two arb checks are rigorous balls. All mpmath results are diagnostics.
"""
from functools import lru_cache
from math import comb, gcd
from flint import arb, ctx
import mpmath as m

def check(x):
    if not x:
        raise ArithmeticError("failed check")

def cusp_check():
    # Each Q exponent is 2 min(i,e)-i+max(3-2e,0).
    a=(1,-1,-1,1)
    for e in range(4):
        c=[0]*4
        for i in range(4):
            c[2*min(i,e)-i+max(3-2*e,0)]+=a[i]
        check(c==([1,-1,-1,1] if e in (0,3) else [1,0,-1,0]))
        print("v2(c) =",e,"cusp polynomial coefficients",c)
    def caction(e):
        f=lambda t:[1,0,2,3][3-t]
        return f(f(e))
    check([caction(e) for e in range(4)]==[1,0,3,2])
    # S after W8. Both negate f, C fixes it.
    def action(t):
        x,y,z,w=t
        return [w,z-x,y+3*x,-x]
    for t in [list(a),[1,-2,2,-1]]:
        check(action(action(t))==[-u for u in t])
    print("C cusp swap and sign checks passed")

@lru_cache(None)
def ap(p):
    # E_min: y^2=x^3+x^2-15x+18. Count affine points also at bad primes.
    ysq=[0]*p
    for y in range(p):
        ysq[y*y%p]+=1
    return p-sum(ysq[(x**3+x*x-15*x+18)%p] for x in range(p))

def an(n):
    prod=1
    for p in range(2,n+1):
        if n%p:
            continue
        t=ap(p)
        prev,cur=1,t
        n//=p
        while not n%p:
            prev,cur=cur,t*cur-(p*prev if 120%p else 0)
            n//=p
        prod*=cur
    return prod

def balls():
    ctx.prec=380
    pi=arb.pi()
    a=2*pi/arb(120).sqrt()
    r=(-a).exp()
    M=224
    def term(n):
        t=a*n
        return an(n)*((1+t)*(-t).exp()/n**2-a*a*(-t).ei())
    tail=r**(M+1)*((1+2*a*(M+1))/(1-r)+2*a*r/(1-r)**2)
    l2=sum(term(n) for n in range(1,M+1))+arb(0,tail.upper())
    check([ap(p) for p in (2,3,5)]==[0,1,1])
    target=15*l2/pi**2
    K=320
    walk=arb(2).log()+sum(arb(4**n-(comb(n,n//2)**2 if n%2==0 else 0))/(n*6**n)
                               for n in range(1,K+1))
    walk+=arb(0,(3*(arb(2)/3)**(K+1)/(K+1)).upper())
    print("Arb target (Fricke M=224)",target)
    print("Arb nonreturn (K=320)    ",walk)
    print("difference",target-walk)
    check(target.overlaps(walk) and (target-walk).rad()<arb("1e-48"))
    return m.mpf(target.mid().str(60,radius=False))

def band(d, target=None):
    pi=m.pi
    d=m.mpf(d)
    k=d+4
    a=k/2
    b=m.sqrt(d*(d+8))/2
    cut=m.acos((d/2-b)/2)
    def D(theta):
        u=-2*m.cos(theta)
        return u*u*(d+2+u)/(2*d)-1
    I=m.quad(lambda t:m.acosh(max(1,D(t))),[cut,pi])/pi
    # Differentiated integral after t=sqrt(a^2-4 sin(phi)^2).
    deriv=m.quad(lambda t:1-d/(2*m.sqrt(a*a-4*m.sin(t)**2)),[0,pi/2])*2/pi
    prob=1-2*d*m.ellipk(16/k**2)/(pi*k)
    print("d =",d," I_minus",m.nstr(I,31)," -2d I_minus'",m.nstr(deriv,29))
    check(abs(deriv-prob)<m.mpf("1.e-36"))
    if target is None:
        return
    print("band vs target",m.nstr(2*I+m.log(d)-target,6))
    check(abs(2*I+m.log(d)-target)<m.mpf("1.e-36"))
    # Log transmission via power of the one-step matrix, not an SSH chain.
    for n in (1,2,4,8,16):
        def loss(t):
            c=D(t)
            u=m.chebyu(n-1,c)
            return m.log1p((c*u)**2)/2
        for t in [pi/2,cut,pi]+[pi*(1+m.mpf(j)/10)/2 for j in range(1,10)]:
            z=D(t)
            T=m.matrix([[2*z,-1],[1,0]])**n
            L=m.log((m.norm(T)**2+2)/4)/2
            check(abs(L-loss(t))<m.mpf("1.e-36"))
        points=[pi/2]+[pi*(1+m.mpf(j)/(3*n))/2 for j in range(1,3*n)]+[pi]
        approx=m.quad(loss,points,method='gauss-legendre')/(pi*n)
        print("n =",n," mean loss / n",m.nstr(approx,21)," n*(mean/n - I)",m.nstr(n*(approx-I),18))
        check(-m.log(2)/2<=n*(approx-I)<=m.log(1+25*n*n)/4)
    def offset(t):
        z=D(t)
        r=abs(z*z-1)
        if r==0:
            return 0
        return m.log((1+1/m.sqrt(r))/2 if z<1 else z/(2*m.sqrt(r)))
    C=m.quad(offset,[pi/2,cut,pi])/pi
    print("asymptotic n*(mean/n-I)",m.nstr(C,18))
    q=m.sqrt(2)
    D=-(m.zeta(3)/16+m.zeta(2)/q)/(4*pi)
    E=3/(8*pi)*(q*m.zeta(2)/3+m.zeta(3)/8+125*q*m.zeta(4)/1536+m.zeta(5)/192)
    Efull=3/(4*pi)*(4*q*m.zeta(2)/3-83*q*m.zeta(4)/768)
    print("n^-2 and n^-4 for half log, right half",m.nstr(D,18),m.nstr(E,18))
    print("n^-2 and n^-4 for full log, both halves",m.nstr(-pi*q/6,18),m.nstr(Efull,18))
    print("n=16 scaled residual",m.nstr(n**4*(n*(approx-I)-C-D/n**2),14))
    # Compare the two asymptotic corrections with the directly integrated trace.
    check(abs(n**4*(n*(approx-I)-C-D/n**2)-E)<m.mpf("0.01"))

if __name__=="__main__":
    m.mp.dps=47
    cusp_check()
    v=balls()
    for d in ["0.25","1","2","4","16"]:
        band(d,v if d=="2" else None)
