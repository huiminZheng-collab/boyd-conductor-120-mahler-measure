"""Exact independent audit of the level 120 q-series, cusps, and pairing factors.
Python 3 standard library only. All numerical data are integral or rational.
No external coefficient files, modular-symbol normalization, or Manin constants.
"""
from fractions import Fraction as F
from math import gcd, isqrt

N=120
odd=(1,3,5,15)
al=(1,-1,-1,1)
one=(1,1,1,1)
def require(v):
    if not v: raise ArithmeticError
def tensor(r,s):
    return {(1<<i)*j:a*b for i,a in enumerate(r) for j,b in zip(odd,s)}
expo={
  'G':tensor(al,al),'h':tensor((1,-2,2,-1),one),
  'U':tensor((2,-1,-1,2),al),'V':tensor((1,0,0,-1),one),
  'D':tensor((2,-1,0,0),al),
  'A':tensor((0,1,1,0),al),'B':tensor((0,2,-2,0),one),
  'W':tensor((4,-2,2,-4),one),
  'F':tensor((2,1,-5,2),al),'P':tensor((0,3,-3,0),al)
}
def first(c,r):
    w=N//gcd(c*c,N)
    m=F(0); phase=F(0); norm2=F(1)
    for t,n in r.items():
        g=gcd(t,c); a=t//g; d0=c//g
        d=pow(a,-1,d0); b=(a*d-1)//d0
        ds=F(0)+sum((F(i,d0)-F(1,2))*(F(d*i%d0,d0)-F(1,2)) for i in range(1,d0))
        phase+=n*(F(a+d,24*d0)-ds/2-F(1,8)-F(b*g,24*t))
        m+=F(w*n*g*g,24*t)
        norm2*=F(g,t)**n
    require(m.denominator==1)
    return int(m),phase%1,norm2
for key,r in expo.items():
    u=sum(r[t]*t for t in r); v=sum(r[t]*(N//t) for t in r)
    d=F(1)
    for t in r:d*=F(t)**r[t]
    require(sum(r.values())==0 and u%24==v%24==0)
    require(isqrt(d.numerator)**2==d.numerator and isqrt(d.denominator)**2==d.denominator)
    print("eta",key,u,v,d)
for t in expo['G']:
    require(expo['U'][t]==2*expo['G'][t]+expo['A'][t])
    require(expo['V'][t]==expo['h'][t]+expo['B'][t])
    require(expo['W'][t]==4*expo['V'][t]-expo['B'][t])
def pair(c,a,b):
    m,f,x=first(c,expo[a]);n,g,y=first(c,expo[b])
    return (F(m*n,2)+n*f-m*g)%1, x**n/y**m
cap=0
for i in range(4):
    for d,z in zip(odd,al):
        c=d*(1<<i)
        data={j:first(c,r) for j,r in expo.items()}
        m=[data[j][0] for j in expo]
        require(m[:5]==[z*al[i],3*(-1)**i,z*(4,0,0,4)[i],(7,1,-1,-7)[i],4*z*(i==0)])
        theta,x=pair(c,'U','V')
        require(theta==0 and x*F(64)**(2*m[4])==1)
        require(data['F'][0]==4*z*(1,0,-1,0)[i])
        if c!=N:
            cap-=min(0,m[1],2*m[0],data['P'][0]+m[1]+2*m[0],data['P'][0])
        q0,q1=pair(c,'G','h')
        require(q0==F(1,2) and q1**2*F(2)**(2*data['F'][0])==1)
        print("c",c,"orders",m,"tame U,V * 64,D OK","G,h (phase, squared norm)",pair(c,'G','h'))
# The shift S acting on eta exponent vectors, and W8 reversing indices.
def rm(v):
    a,b,c,d=v
    return (d,c-a,b+3*a,-a)
for v,s in [(al,-1),((1,-2,2,-1),-1),((0,1,1,0),1),((0,2,-2,0),1)]:
    require(rm(rm(v))==tuple(s*z for z in v))
M=85
# q-series in Z[[q]] / q^M.
def mul(a,b):
    v=[0]*M
    for i,r in enumerate(a):
        if r:
            for j in range(M-i):v[i+j]+=r*b[j]
    return v
def shift(a,t):return ([0]*t+a)[:M]
def plus(*pairs):return [sum(m*a[i] for m,a in pairs) for i in range(M)]
def inv(a):
    require(abs(a[0])==1)
    ans=[a[0]]+[0]*(M-1)
    for i in range(1,M):ans[i]=-a[0]*sum(a[j]*ans[i-j] for j in range(1,i+1))
    return ans
def ep(name):
    a=[1]+[0]*(M-1)
    for d,v in expo[name].items():
        for k in range(d,M,d):
            for _ in range(abs(v)):
                if v>0:
                    for i in range(M-1,k-1,-1):a[i]-=a[i-k]
                else:
                    for i in range(k,M):a[i]+=a[i-k]
    return a
g,h=ep('G'),ep('h')
l=plus((1,shift(g,2)),(1,inv(g)),(-1,shift([1]+[0]*(M-1),1))) # q L
r=plus((1,h),(4,shift(inv(h),6)),(-1,mul(mul(l,l),l)),(1,shift(mul(l,l),1)),(5,shift(l,2)),(-1,shift([1]+[0]*(M-1),3)))
require(not any(r))
print("h+4/h - L^3 + L^2 + 5L - 1 = O(q^%d)"%(M-3))
p=mul(plus((-1,h),(-2,shift(mul(g,g),5))),inv(plus((1,mul(h,mul(g,g))),(2,shift([1]+[0]*(M-1),1))))) # q^2 p
require(not any(plus((1,p),(1,ep('P')))))
require(not any(plus((1,mul(p,mul(g,g))),(1,ep('F')))))
print("p=-P and p*G^2=-F checked to series precision.")
print("h+2G^2-P(hG^2+2), pole bound away from infinity:",cap,"versus q order >=",M-3)
require(cap<M-3)
t=plus((1,mul(p,p)),(1,shift(mul(p,mul(l,l)),0)),(-7,shift(p,2)),(1,shift([1]+[0]*(M-1),4)))
require(not any(t))
# f = -theta p / (2pL), theta=q*d/dq.
f=shift(mul([(2-i)*v for i,v in enumerate(p)],inv(mul(p,l))),1)
def prime_coeff(prime):
    if prime==2:return 0
    return -sum((lambda a: -1 if a==prime-1 else a)(pow(x*(x*x+28*x+16),(prime-1)//2,prime)) for x in range(prime))
def ap(n):
    v=1
    for q in range(2,n+1):
        if n%q:continue
        a=prime_coeff(q);b=0;c=1
        while n%q==0:
            b,c=c,a*c-(q if N%q else 0)*b
            n//=q
        v*=c
    return v
coeff=[ap(i) for i in range(1,M)]
require(f[0]==0 and f[1:]==[2*c for c in coeff])
print("weight two q-coefficients through",M-1,"match by point count. Sturm bound",48)
print("a_1 ... a_16",coeff[:16])
# Euler coefficients including both bad parts. z numerator zeta(2s)^{-1}.
def mob(n):
    r=1
    for j in range(2,n+1):
        if n%j==0:
            n//=j
            if n%j==0:return 0
            r=-r
    return r
def pos(n):
    return sum(v*d*sum(i for i in range(1,n//d+1) if (n//d)%i==0) for d,v in expo['V'].items() if n%d==0)
def base(n):return sum(mob(m)*m*m*sum(ap(k)*ap(n//(m*m*k))*k for k in range(1,n//(m*m)+1) if n%(m*m*k)==0) for m in range(1,isqrt(n)+1) if n%(m*m)==0)
# s+1 scale. (1-2^-2s)^-1, (1-3^-s)^-1 and (1-5^-s)^-1.
def extra(n):
    m=n
    while m%4==0:m//=4
    for k in (3,5):
        while m%k==0:m//=k
    return n if m==1 else 0
for n in range(1,201):
    require(ap(n)*pos(n)==sum(base(n//d)*extra(d) for d in range(1,n+1) if n%d==0))
print("V Rankin Euler coefficients 1..200 OK")

