"""Pure Python certificate for the conductor 120 comparison.
No floating point, external package, data file or network required.
Use python -B boyd6_certificate.py. Checks also run with -O.
"""
from math import gcd
from fractions import Fraction
from itertools import product

N = 120
n = 82   # represent Z[[q]] / q^n
J = [1, 3, 5, 15]
D = [2**i*j for i,j in product(range(4), J)]
alt, plus = [1,-1,-1,1], [1,1,1,1]
g2, h2, u2 = alt, [1,-2,2,-1], [2,-1,-1,2]
one = [1]+[0]*(n-1)

def check(x):
    if not x:
        raise ArithmeticError("identity failed")

def scale(a, v):
    return [a*t for t in v]

def add(*vs):
    return list(map(sum, zip(*vs)))

def shift(v, i):
    return ([0]*i+v)[:n]

def mul(a,b):
    c=[0]*n
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:n-i]):
                c[i+j] += x*y
    return c

def inv(a):
    check(a[0]==1)
    b=[1]
    for i in range(1,n):
        b.append(-sum(a[j]*b[i-j] for j in range(1,i+1)))
    check(mul(a,b)==one)
    return b

def unit(name,u,v):
    e={2**i*j: u[i]*v[k] for i in range(4) for k,j in enumerate(J)}
    def dot(f):
        return sum(e[d]*f(d) for d in D)
    sign = Fraction(1)
    for d in D:
        sign *= Fraction(d)**e[d]
    a,b = dot(lambda d:d), dot(lambda d:N//d)
    check(dot(lambda _:1)==0 and a%24==b%24==0)
    check(sign in (1,Fraction(1,16)))
    orders=[]
    for c in D:
        w=N//gcd(c*c,N)
        order=w*dot(lambda d:Fraction(gcd(c,d)**2,d))/24
        check(order.denominator==1)
        orders.append(int(order))
    print(name,"eta sums",a,b,"character product",sign,"orders",orders)
    mag = {"G":1, "H":3, "U":4, "P":2}[name]
    for i,c in enumerate(D):
        j=J.index(gcd(c,15))
        r=i//4
        expected={"G":alt[r]*alt[j], "H":3*(-1)**r, "P":[2,2,-2,-2][r]*alt[j],
                  "U":[4,0,0,4][r]*alt[j]}[name]
        check(orders[i]==expected and abs(orders[i])<=mag)
    f=one[:]
    # Euler product, with the leading monomial removed.
    for d in D:
        for k in range(d,n,d):
            for _ in range(abs(e[d])):
                if e[d]>0:
                    for i in range(n-1,k-1,-1):
                        f[i]-=f[i-k]
                else:
                    for i in range(k,n):
                        f[i]+=f[i-k]
    return f

def prime_trace(p):
    # The minimal equation is v^2=u^3+u^2-15u+18.
    points=sum((v*v-u**3-u**2+15*u-18)%p==0
               for u,v in product(range(p),repeat=2))
    return p-points

def coefficient(m):
    a=1
    for p in range(2,m+1):
        if m%p:continue
        t=prime_trace(p)
        b,c=1,t
        m//=p
        while m%p==0:
            b,c=c,t*c-(p*b if N%p else 0)
            m//=p
        a*=c
    return a

def transform(v):
    a,b,c,d=v
    return [-a,b+3*a,c-a,d][::-1]

def comm(v):
    return transform(transform(v))

def main():
    print("cusp denominators",D)
    g=unit("G",g2,alt)
    h=unit("H",h2,plus)
    unit("U",u2,alt)
    # Actual functions G=q*g, H=q^(-3)*h, Z=G+1/G=q^(-1)*z.
    z=add(shift(g,2),inv(g))
    L=add(z,scale(-1,shift(one,1)))
    z2=mul(z,z)
    check(add(h,scale(4,shift(inv(h),6)))==
          add(mul(z,z2),scale(-4,shift(z2,1)),scale(4,shift(one,3))))
    check(n-3>16*3)
    print("eta identity vanishing order >=",n-3, "pole degree bound",16*3)
    # p=-q^(-2)*r, L_actual=q^(-1)*L.
    g2q=mul(g,g)
    r=mul(add(h,scale(2,shift(g2q,5))),inv(add(mul(h,g2q),scale(2,shift(one,1)))))
    check(r==unit("P",[0,3,-3,0],alt))
    check(n-3>24+16+16)
    print("p=-P identity after clearing denominators: order >=",n-3,"pole degree bound",24+16+16)
    check(add(r,shift(inv(r),4))==add(mul(L,L),scale(-7,shift(one,2))))
    # 2*phi^*(dX/Y) / (dq/q) = q*(2-theta(r)/r)/L.
    theta=[i*a for i,a in enumerate(r)]
    twice=shift(mul(add(scale(2,one),scale(-1,mul(theta,inv(r)))),inv(L)),1)
    sturm=(N*3//2*4//3*6//5)*2//12
    coeff=[0]+[coefficient(i) for i in range(1,n)]
    check(sturm==48 and n>sturm and twice==scale(2,coeff))
    check([coefficient(p) for p in (2,3,5)]==[0,1,1])
    print("newform coefficients 1 through",sturm,coeff[1:sturm+1])
    print("all",n-1,"coefficients agree")
    A=add(u2,scale(-2,g2))
    check(comm(g2)==scale(-1,g2) and comm(h2)==scale(-1,h2))
    check(A==[0,1,1,0] and comm(A)==A)
    check(h2[::-1]==scale(-1,h2) and u2[::-1]==u2)
    print("C signs on G,H,A: -1,-1,+1")
    # Coefficients of the intermediate cusp terms, as Laurent polynomials in 2^s.
    for e in [1,2]:
        ans={}
        for i in range(4):
            mid=int(i in [1,2])
            k=2*min(i,e)-i-mid
            ans[k]=ans.get(k,0)+(-1)**mid
        check(set(ans.values())=={0})
        print("middle cusp",e,"coefficients",ans)

if __name__=="__main__":
    main()
