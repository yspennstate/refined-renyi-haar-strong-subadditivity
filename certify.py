"""Exact rational certificates for the balanced refined Renyi gap.
Python >= 3.9, standard library only. Do not run with -O.
References to equations are to NIST DLMF 5.11(i),(ii).
"""
from fractions import Fraction as F
from math import prod
from functools import lru_cache
import json

if not __debug__:
    raise RuntimeError("Assertions required")
S=10**53
N=128
B=tuple(map(F,('1/6','-1/30','1/42','-1/30','5/66','-691/2730',
               '7/6','-3617/510','43867/798','-174611/330','854513/138')))

def rounded(x):
    return F((x*S)//1,S)
class I:
    # Closed rational intervals. Round both ends outwards after each operation.
    def __init__(self,lo,hi=None):
        a=F(lo); b=a if hi is None else F(hi)
        assert a<=b
        self.l=rounded(a)
        self.u=-rounded(-b)
    def __neg__(self):return I(-self.u,-self.l)
    def __add__(self,b):
        b=ip(b)
        return I(self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __sub__(self,b):return self+-ip(b)
    def __rsub__(self,b):return ip(b)+-self
    def __mul__(self,b):
        b=ip(b)
        v=(self.l*b.l,self.u*b.l,self.l*b.u,self.u*b.u)
        return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=ip(b)
        assert b.l>0
        return self*I(1/b.u,1/b.l)
    def show(self,n=36):
        scale=10**n
        def digit(x):
            sign='-' if x<0 else ''
            return sign+str(abs(x)//scale)+'.'+str(abs(x)%scale).zfill(n)
        return [digit((self.l*scale)//1),digit(-((-self.u*scale)//1))]

def ip(a):return a if isinstance(a,I) else I(a)

@lru_cache(None)
def logsmall(x):
    # 2 atanh((x-1)/(x+1)), bound the positive tail by a geometric sum.
    assert 1<=x<=2
    t=(x-1)/(x+1)
    term=t
    ans=F(0)
    for j in range(56):
        ans+=term/(2*j+1)
        term*=t*t
    return I(2*ans,2*ans+2*term/(113*(1-t*t)))
@lru_cache(None)
def logpoint(x):
    x=F(x)
    assert x>0
    k=x.numerator.bit_length()-x.denominator.bit_length()
    v=x/F(2)**k
    if v<1:k-=1; v*=2
    return k*logsmall(F(2))+I(logsmall(rounded(v)).l,logsmall(-rounded(-v)).u)
def log(a):
    a=ip(a)
    return I(logpoint(a.l).l,logpoint(a.u).u)

@lru_cache(None)
def stir(x):
    # log Gamma minus 1/2 log(2 pi), and digamma.
    assert x>0
    val=(x-F(1,2))*log(x)-x
    psi=log(x)-1/(2*x)
    for k,b in enumerate(B[:-1],1):
        val+=I(b/(2*k*(2*k-1)*x**(2*k-1)))
        psi-=I(b/(2*k*x**(2*k)))
    r=abs(B[-1])/(22*21*x**21)
    s=abs(B[-1])/(22*x**22)
    return val+I(-r,r),psi+I(-s,s)
def gamma_pair(x):
    # Cancel the constant by subtracting the same expression at Gamma(1).
    x=F(x)
    v,psi=stir(x+N)
    v-=stir(F(1+N))[0]
    v-=log(prod((x+j)/(1+j) for j in range(N)))
    psi-=I(sum(1/(x+j) for j in range(N)))
    return v,psi
def g1(p):
    a,da=gamma_pair(1+2*p)
    b,db=gamma_pair(1+p)
    c,dc=gamma_pair(2+p)
    return a-b-c-p*(2*da-db-dc)
def gd(p,d):
    # Coefficients of M and their derivatives in p, at c=d^(-2).
    assert 4<=p<=5 and d>=2
    T,D=F(1),F(0)
    A,L=T,D
    for n in range(68):
        r=(p-n)*(p-1-n)/((n+1)*(n+2)*d*d)
        dr=(2*p-1-2*n)/((n+1)*(n+2)*d*d)
        T,D=r*T,r*D+dr*T
        A+=T; L+=D
    # From here |r|<=1/4 and |dr|<=1/2, hence the omitted derivative
    # sum <= |D|/3 + 8|T|/9, and the omitted function sum <= |T|/3.
    tail=abs(D)/3+8*abs(T)/9
    M=I(A-abs(T)/3,A+abs(T)/3)
    deriv=I(L-tail,L+tail)
    return log(M)-p*deriv/M-log(d)
def gap(p,d):return 2*(g1(p)-gd(p,d))
def prove():
    left=F('4.188812110056125841991849652147')
    right=left+F(1,10**30)
    low=gap(left,2); high=gap(right,2)
    assert low.l>0>high.u
    gaps={d:gap(F(5),d) for d in range(2,7)}
    assert gaps[2].u<gaps[3].l and gaps[3].u<0
    assert all(gaps[d].l>0 for d in range(4,7))
    ub=2*(g1(F(5))+log(7))
    assert ub.l>0
    assert gap(F(4),2).l>0
    print(json.dumps(dict(root_endpoints=[str(left),str(right)],gap_left=low.show(40),
        gap_right=high.show(40),gaps_order_5={k:v.show(14) for k,v in gaps.items()},
        lower_bound_all_d_ge_7_order_5=ub.show(14)),indent=2))
if __name__=='__main__':prove()
