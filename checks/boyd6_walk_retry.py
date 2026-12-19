"""Checks for the lattice-walk calculation in Section 6. Run python -B boyd6_walk_retry.py.
Needs Python 3, python-flint, sympy and mpmath. No local data, no network.
The arithmetic side is computed from prime point counts, not from the walk.
"""
from math import comb
import sympy as sy
from flint import arb, ctx
import mpmath as mp


def verify(condition):
    if not condition:
        raise ArithmeticError("certificate check failed")


def algebra():
    s, c, g, p = sy.symbols("s c g p")
    A, R = s / 2 + 2, s / 2 + 2*c
    # b = cos^2(t), D = sin^2(2t), J = cosh^2(ell/2).
    b = (A**2-R**2)/4
    D = (1-c)*(s+2+2*c)*(2*c**2+s*c-s)
    J = c**2*(s+2+2*c)/s
    verify(sy.expand(4*b*(1-b)-D) == 0)
    verify(sy.factor(J-1-(1+c)*(2*c**2+s*c-s)/s) == 0)
    # ell = 2 acosh sqrt(J). Both signs fixed analytically.
    verify(sy.factor(sy.diff(J,s)**2/(J*(J-1)*(1-c**2))-4*c**2/(s**2*D)) == 0)
    Z = g+1/g
    v = -(g**2+p)/(1+p*g**2)
    rel = p**2-(7-(Z-1)**2)*p+1
    numerator = sy.together(v+1/v-2-Z**2*(Z-4)/2).as_numer_denom()[0]
    verify(sy.rem(numerator,rel,p)==0)
    verify(sy.factor(v.subs(g,1/g)*v-1)==0)
    verify(sy.factor(v.subs(p,1/p)*v-1)==0)
    # Exact local series of the small-p branch with g tending to 0.
    B = 7-(Z-1)**2
    psmall = sy.series(1/B,g,0,5).removeO()  # p - 1/B = O(g^6).
    verify(sy.series(psmall,g,0,4).removeO()==-g**2-2*g**3)
    verify(sy.series(v.subs(p,psmall),g,0,4).removeO()==2*g**3)
    # Renewal convolution for first return of a 1D simple walk.
    for n in range(1,81):
        count = sum((comb(2*k,k)//(2*k-1))*comb(2*n-2*k,n-k) for k in range(1,n+1))
        verify(count==comb(2*n,n))
    print("Exact renewal n<=80, Jacobian, primitive, cover and local orders: OK")


def walk(M):
    value = arb(6).log()
    for n in range(1,M+1):
        value -= arb(comb(2*n,n)**2)/(2*n*36**n)
    ratio = arb(4)/9
    error = ratio**(M+1)/(2*(M+1)*(1-ratio))
    return value + arb(0,error.abs_upper())


def coefficients(M):
    # f attached to v^2=u^3+u^2-15u+18, a_2=0, a_3=a_5=1.
    a = [0,1]
    for n in range(2,M+1):
        p = next(d for d in range(2,n+1) if n%d==0)
        if p==n:
            if p in (2,3,5):
                a.append(0 if p==2 else 1)
            else:
                squares = {v*v%p for v in range(p)}
                ss = [(u**3+u*u-15*u+18)%p for u in range(p)]
                a.append(-sum(0 if r==0 else (1 if r in squares else -1) for r in ss))
        else:
            a.append(a[p]*a[n//p]-(p*a[n//p**2] if n%p**2==0 and 120%p else 0))
    return a


def mellin(M):
    a = coefficients(M)
    print("a_1..a_15 =",a[1:16])
    C = 2*arb.pi()/arb(120).sqrt()
    value = arb(0)
    for n in range(1,M+1):
        x = C*n
        if a[n]:
            value += a[n]*((1+x)*(-x).exp()/n**2+C**2*x.expint(1))
    error = 2*(arb(1)/(M+1)+2*C)*(-C*(M+1)).exp()/(1-(-C).exp())
    return value + arb(0,error.abs_upper())


def real_period():
    # Floating cross-check only. u=u0*(1-z^2) regularizes the endpoint.
    mp.mp.dps = 65
    u0 = mp.acos((mp.sqrt(5)-1)/2)

    def height(z):
        c = mp.cos(u0*(1-z*z))
        return 2*u0*z * 2*mp.acosh(max(mp.mpf(1),c*mp.sqrt(2+c)))

    v = mp.log(2) + 2/mp.pi*mp.quad(height,[0,1])
    for j in range(1,66):
        t = mp.pi*j/66
        if j==33:
            continue
        p = mp.exp(2j*t)
        c = (mp.sqrt(9-4*mp.cos(t)**2)-1)/2
        u = mp.sign(mp.cos(t))*mp.acos(c)
        g = -mp.exp(1j*u)
        r = -(g*g+p)/(1+p*g*g)
        verify(abs(r.imag)<mp.mpf("1e-56") and r.real < -1)
        verify(abs(mp.log(abs(r))-2*mp.acosh(c*mp.sqrt(2+c)))<mp.mpf("1e-56"))
    print("Signed-branch test, 64 interior samples: OK")
    print("Real branch integral incl. log 2 (floating):",mp.nstr(v,59))
    return v


if __name__=="__main__":
    algebra()
    ctx.dps=100
    mu = walk(200)
    L2 = mellin(295)
    ratio = arb.pi()**2*mu/L2
    print("Killed lattice loop sum (Arb):",mu)
    print("Mellin L(f,2) (Arb):",L2)
    print("pi^2 * walk / Mellin (Arb):",ratio)
    verify(ratio.rad() < arb("1e-65"))
    v=real_period()
    verify(abs(v-mp.mpf(mu.mid().str(63,radius=False)))<mp.mpf("1e-55"))
