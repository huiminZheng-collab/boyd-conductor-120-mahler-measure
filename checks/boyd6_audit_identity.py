"""Independent exact audit at level 120. Only the Python standard library is used."""
from fractions import Fraction as F
from math import gcd,prod
N=120
J=(1,3,5,15)
g=(1,-1,-1,1)
h=(1,-2,2,-1)
u=(2,-1,-1,2)
v=(1,0,0,-1)
def demand(condition):
    if not condition: raise ValueError("audit failed")
def eta(r,signed):
    return {2**i*j:x*(-1 if signed and j in (3,5) else 1)
            for i,x in enumerate(r) for j in J}
def cusp(t,c):
    return sum(F((N//gcd(N,c*c))*gcd(c,j)**2*x,24*j) for j,x in t.items())
for r,signed in ((g,True),(h,False),(u,True),(v,False)):
    t=eta(r,signed)
    a,b,c=sum(j*x for j,x in t.items()),sum(N//j*x for j,x in t.items()),prod(F(j)**x for j,x in t.items())
    demand(not sum(t.values()) and a%24==b%24==0)
    for p in (2,3,5):
        nu=0
        for j,x in t.items():
            while j%p==0:
                nu+=x
                j//=p
        demand(nu%2==0)
    print("eta exponents",r,"signed",signed,"sums",a,b,"product",c)
    orders=[[cusp(t,2**i*j) for j in J] for i in range(4)]
    demand(all(x.denominator==1 for row in orders for x in row))
    print("  cusp orders by e, j",[[int(x) for x in row] for row in orders])
    if r in (g,h):
        demand(all(abs(x)==(1 if r==g else 3) for row in orders for x in row))
M=96
def shift(a,m):
    return [0]*m+a[:M+1-m]
def add(*args):
    return [sum(x) for x in zip(*args)]
def mul(a,b):
    return [sum(a[j]*b[n-j] for j in range(n+1)) for n in range(M+1)]
def scale(a,c):
    return [x*c for x in a]
def inv(a):
    demand(a[0]==1)
    b=[1]
    for n in range(1,M+1):
        b.append(-sum(b[j]*a[n-j] for j in range(n)))
    return b
def eta_norm(t):
    # Multiply Euler factors, with the initial q-power removed.
    a=[1]+[0]*M
    for d,m in t.items():
        for e in range(d,M+1,d):
            for _ in range(abs(m)):
                if m<0:
                    for n in range(e,M+1): a[n]+=a[n-e]
                else:
                    for n in range(M,e-1,-1): a[n]-=a[n-e]
    return a
one=[1]+[0]*M
G=eta_norm(eta(g,True)) # G/q
H=eta_norm(eta(h,False)) # h*q^3
Z=add(inv(G),shift(G,2)) # Z*q
Z2=mul(Z,Z)
LHS=add(H,scale(shift(inv(H),6),4),scale(mul(Z,Z2),-1),scale(shift(Z2,1),4),scale(shift(one,3),-4))
print("G/q",G[:8],"q^3 h",H[:8])
demand(not any(LHS))
print("ord_infty(h+4/h-Z^3+4Z^2-4) >=",M-2,"> 45")
A0=add(H,scale(shift(mul(G,G),5),2)) # q^3 (h+2G^2)
B0=add(mul(H,mul(G,G)),scale(shift(one,1),2)) # q (hG^2+2)
P0=mul(A0,inv(B0)) # -q^2 p
LL=add(Z,scale(shift(one,1),-1)) # q L
demand(not any(add(P0,shift(inv(P0),4),scale(mul(LL,LL),-1),scale(shift(one,2),7))))
print("-q^2 p",P0[:8],"q L",LL[:8])
theta=add(one,mul([n*x for n,x in enumerate(G)],inv(G)))
den=add(H,scale(shift(inv(H),6),-4))
new=shift(mul(mul(theta,mul(Z,add(Z,scale(shift(one,1),-2)))),inv(den)),1)
nu=add(scale(one,-2),mul([n*x for n,x in enumerate(P0)],inv(P0)))
new2=shift(mul(nu,inv(LL)),1)
demand(all(2*a==-b for a,b in zip(new,new2)))
def trace(p):
    if p==2: return 0  # additive
    sq={i*i%p for i in range(p)}
    return -sum((0 if not a else 1 if a in sq else -1)
                for a in ((x**3+x*x-15*x+18)%p for x in range(p)))
def coeff(n):
    a=1
    for p in range(2,n+1):
        if n%p: continue
        ap=trace(p)
        x,y=1,ap
        while n%p==0:
            n//=p
            x,y=y,ap*y-(0 if N%p==0 else p*x)
        a*=x
    return a
E=[0]+[coeff(n) for n in range(1,M+1)]
demand(new==E)
print("f from eta, differential, and direct point counts agree through",M)
print("first 48 coefficients",E[1:49])
def S(r):
    a,b,c,d=r
    return -a,3*a+b,c-a,d
def W(r):return r[::-1]
def T(r):return W(S(W(S(r))))
for r,z,m in [(u,g,2),(v,h,1)]:
    plus=tuple(x-m*y for x,y in zip(r,z))
    demand(S(plus)==plus and T(plus)==plus and T(z)==tuple(-x for x in z))
    print("T",r,"=",T(r),"plus",plus,"minus",tuple(m*x for x in z))
print("All exact checks passed")
