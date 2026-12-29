"""Rational certificate for the physical SSA threshold of the refined Page profile.

Python 3.10+, no packages. All sign decisions use integers or fractions.
Run as a script. This file never accesses a network or reads data files.
"""
from fractions import Fraction as Q
from math import comb, factorial
from functools import lru_cache

def require(ok, message):
    if not ok:
        raise ArithmeticError(message)

class Poly(dict):
    """Integer polynomials in (p-4,c)."""

    def __add__(self, b):
        b = constant(b) if isinstance(b, int) else b
        out = Poly(self)
        for key, val in b.items():
            out[key] = out.get(key, 0) + val
        return Poly((k,v) for k,v in out.items() if v)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        if isinstance(b, int):
            return Poly((k, a*b) for k,a in self.items() if a*b)
        out = Poly()
        for (i,j), a in self.items():
            for (k,l), e in b.items():
                key = i+k, j+l
                out[key] = out.get(key, 0) + a*e
        return Poly((k,v) for k,v in out.items() if v)

    __rmul__ = __mul__

    def diff(self, variable):
        if variable == 0:
            return Poly(((i-1,j), v*i) for (i,j),v in self.items() if i)
        return Poly(((i,j-1), v*j) for (i,j),v in self.items() if j)

    def norm(self):
        return sum(abs(v)*Q(3,10)**i for (i,j),v in self.items())

def constant(a):
    return Poly({(0,0):a})

p = Poly({(0,0):4,(1,0):1})
c = Poly({(0,1):1})

@lru_cache(None)
def transform(n, low, high, den):
    # Columns are (low+high*w)^j (1+w)^(n-j) for j=0,...,n,
    # multiplied by den^(n-j), where low,high are numerator endpoints.
    cols = []
    for j in range(n+1):
        out = [0]*(n+1)
        for k in range(j+1):
            v = comb(j,k)*low**(j-k)*high**k * den**(n-j)
            for r in range(n-j+1):
                out[k+r] += v*comb(n-j,r)
        cols.append(out)
    return cols

def lower_bound(poly, lo, hi, den, scale):
    """Minimum normalized Bernstein coefficient on the specified box."""
    m = max(i for i,j in poly)
    n = max(j for i,j in poly)
    tf = transform(m, -3, 2, 10)
    mat = [[0]*(n+1) for _ in range(m+1)]
    for (i,j), val in poly.items():
        for a,w in enumerate(tf[i]):
            mat[a][j] += w*val
    tg = transform(n, lo, hi, den)
    result = None
    for a, row in enumerate(mat):
        out = [0]*(n+1)
        for j,val in enumerate(row):
            for b,w in enumerate(tg[j]):
                out[b] += val*w
        for b,v in enumerate(out):
            entry = Q(v, scale*10**m*den**n*comb(m,a)*comb(n,b))
            if result is None or entry < result:
                result = entry
    return result

class Bound:
    """Bound absolute value of approximant and absolute error separately."""
    def __init__(self, size, error=0):
        self.size, self.err = Q(size), Q(error)

    def __add__(self, b):
        return Bound(self.size+b.size, self.err+b.err)

    __sub__ = __add__

    def __mul__(self, b):
        if isinstance(b,int):
            b = Bound(abs(b))
        return Bound(self.size*b.size, self.size*b.err+self.err*(b.size+b.err))

    __rmul__ = __mul__

def numerator(z, a, u, v, w, x, order, ratio):
    # z=M, a=d_p M, u=d_c M, v=d_p u, w=d_c(cu), x=d_p w.
    # G'=first/z^2, G''/(4c)=second/z^3.
    z2 = z*z
    first = -1*z2 - 2*ratio*((u-order*v)*z + order*u*a)
    second = ((w-order*x)*z2 + (order*w*a-ratio*(u*u-2*order*u*v))*z
               - 2*order*ratio*u*u*a)
    return first, second, z2, z2*z

def polynomial_bounds(N=12):
    require(N>=12, "tail degree")
    D = factorial(N)*factorial(N+1)
    z = constant(0)
    coeff = constant(1)
    for n in range(N+1):
        an = coeff*(D//(factorial(n)*factorial(n+1)))
        z = z + Poly(((i,n),val) for (i,j),val in an.items())
        coeff = coeff * (n-p)*(n+1-p)
    a, u = z.diff(0), z.diff(1)
    v, w = u.diff(0), (c*u).diff(1)
    x = w.diff(0)
    f, g, z2, z3 = numerator(z,a,u,v,w,x,p,c)
    # For n>=N, E_n=|a_n|+|d_p a_n|/10 satisfies
    # E_(n+1)<= (n/(n+1))^7 E_n. See proof in the paper.
    E = (an.norm()+an.diff(0).norm()/10)/D
    bounds = []
    for obj, j, factor in [(z,0,1),(a,0,10),(u,1,1),(v,1,10),(w,2,1),(x,2,10)]:
        bounds.append(Bound(obj.norm()/D, factor*E*N**(j+1)/(6-j)))
    bf,bg,bz2,bz3 = numerator(*bounds,Bound(Q(21,5)),Bound(1))
    items = [
        ("G''/(4c) < 0", -g,0,1,2,D**3,bg.err),
        ("G'' < -0.18", -400*c*g - 18*z3,1,2,8,D**3,400*bg.err+18*bz3.err),
        ("G'' > -0.08", 400*c*g + 8*z3,1,2,2,D**3,400*bg.err+8*bz3.err),
        ("G' > -0.01", 100*f+z2,1,2,2,D**2,100*bf.err+bz2.err),
        ("G' < 0.01", z2-100*f,1,2,2,D**2,100*bf.err+bz2.err),
        ("G'(log 2) > -0.066",1000*f+66*z2,1,1,4,D**2,1000*bf.err+66*bz2.err),
        ("G'(log 2) < -0.02",-100*f-2*z2,1,1,4,D**2,100*bf.err+2*bz2.err),
        ("G'(3 log 2 / 2) < -0.145",-1000*f-145*z2,1,1,8,D**2,1000*bf.err+145*bz2.err),
    ]
    failures = []
    margins = []
    for name, obj, lo, hi, den, scale, err in items:
        lower = lower_bound(obj,lo,hi,den,scale)
        print(f"{name:27s} c in [{lo}/{den},{hi}/{den}]  lower {float(lower):.8g}  error <= {float(err):.8g}")
        if lower<=err:
            failures.append(name)
        margins.append(lower-err)
    require(not failures, f"unproved bounds {failures}")
    return margins

def moment_bound(order, ratio, N):
    """Rigorous interval for M and M_p by direct recurrence with fixed-point rounding."""
    require(N >= 12 and Q(37,10)<=order<=Q(21,5) and 0<=ratio<=1,"tail input")
    unit = 10**50
    def times(interval, scalar):
        v,w = interval
        if scalar<0: v,w=w,v
        return v*scalar.numerator//scalar.denominator, -((-w*scalar.numerator)//scalar.denominator)
    def plus(x,y):
        return x[0]+y[0],x[1]+y[1]
    a, b = (unit,unit), (0,0)
    m, derivative = a,b
    for n in range(N):
        r=(n-order)*(n+1-order)*ratio/((n+1)*(n+2))
        dr=(2*order-2*n-1)*ratio/((n+1)*(n+2))
        b=plus(times(b,r),times(a,dr))
        a=times(a,r)
        m,derivative=plus(m,a),plus(derivative,b)
    E=Q(10*max(map(abs,a))+max(map(abs,b)),10*unit)
    tail=E*N/6
    def enclosure(x,err):
        return Q(x[0],unit)-err,Q(x[1],unit)+err
    return enclosure(m,tail),enclosure(derivative,10*tail)

def log_bounds(x, count=48):
    require(1<=x<=2,"log domain")
    y = (x-1)/(x+1)
    total = Q(0)
    # Truncated atanh expansion with its first omitted denominator and geometric tail.
    term = y
    for j in range(count):
        total += 2*term/(2*j+1)
        term *= y*y
    return total, total+2*term/((2*count+1)*(1-y*y))

def ratio_defect(order,N=256):
    (a,A),(b,B)=moment_bound(order,Q(1),N)
    (u,U),(v,V)=moment_bound(order,Q(1,4),N)
    require(min(a,b,u,v)>0, "positive moment data")
    # G(0)-G(log 2)=log(2M(1)/M(1/4))-p*(M_p/M(1)-M_p/M(1/4)).
    low, high = 2*a/U,2*A/u
    k=0
    while low>=2:
        low/=2
        high/=2
        k+=1
    l2,h2=log_bounds(Q(2))
    # Round the log arguments outward. This keeps the certificate small.
    unit = 10**40
    left=Q((low*unit)//1,unit)
    right=Q(-((-high*unit)//1),unit)
    lower=k*l2+log_bounds(left)[0]-order*(B/a-v/U)
    upper=k*h2+log_bounds(right)[1]-order*(b/A-V/u)
    require(lower<=upper,"bad enclosure")
    return lower,upper

def verify():
    margins=polynomial_bounds()
    print("Smallest polynomial margin:",float(min(margins)))
    left=Q("4.188812110056")
    right=Q("4.188812110057")
    for p0 in (left, right):
        low, high=ratio_defect(p0)
        print("p =",p0,"  half defect in",float(low),float(high))
        require(low>0 if p0==left else high<0,"root enclosure failed")
    print("All eight polynomial inequalities and both endpoint signs proved.")

if __name__ == "__main__":
    verify()
