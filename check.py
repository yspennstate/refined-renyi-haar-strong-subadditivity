"""Independent high-precision checks. Run with Python and mpmath 1.3.0.
All logarithms are natural. Numerical checks do not prove a continuum claim.
"""
from mpmath import mp
import json
mp.dps=54
def M(p,c):
    if c==1:
        return mp.gamma(1+2*p)/(mp.gamma(1+p)*mp.gamma(p+2))
    return mp.hyp2f1(1-p,-p,2,c)
def g(p,c):
    return mp.log(M(p,c))-p*mp.diff(lambda v:mp.log(M(v,c)),p)+mp.log(c)/2
def gap(p,d):
    return 2*(g(p,mp.mpf(1))-g(p,mp.mpf(1)/d**2))
def quad(p,c):
    # Different representation. Directly integrate log moments, no parameter differentiation.
    def wz(x):
        z=(1-mp.sqrt(c))**2+4*mp.sqrt(c)*mp.sin(x/2)**2
        w=2/mp.pi*mp.sin(x)**2*z**(p-1)
        return w,z
    a=mp.quad(lambda x:wz(x)[0],[0,mp.pi/2,mp.pi])
    b=mp.quad(lambda x:wz(x)[0]*mp.log(wz(x)[1]),[0,mp.pi/2,mp.pi])
    return mp.log(a)-p*b/a+mp.log(c)/2
def curv(p,t):
    u=mp.cosh(t)
    q=p-1
    c=mp.exp(-2*t)
    b=q*mp.sinh(t)*2*mp.exp(-t)*mp.hyp2f1(2-p,1-p,2,c)/M(p,c)
    return 2*p*mp.coth(t)*b-b*b-p*p+1
def run():
    star=2+mp.sqrt(3)
    out={'mpmath_dps':mp.dps,'threshold':str(star)}
    values=['0.001','0.25','0.5','0.75','1','1.25','1.5','2','2.25','2.5','3','3.1','3.6','3.72','3.732','3.73205',star]
    points=[mp.mpf(10)**(-4+i*mp.mpf(5)/33) for i in range(34)]
    cnt=0; cap=-mp.inf
    for p in map(mp.mpf,values):
        prev=g(p,1)
        for t in points:
            cur=curv(p,t)
            if cur>cap:cap=cur
            val=g(p,mp.exp(-2*t))
            assert cur<2 and val<prev,(p,t,val,prev,cur)
            prev=val
            cnt+=1
    out.update(grid_points=cnt,largest_sample_bprime=str(cap))
    for p in map(mp.mpf,['3.74','4','5','10']):
        t=mp.mpf('0.00001')
        measured=(g(p,mp.exp(-2*t))-g(p,1))/t**2
        predicted=(p*p-4*p+1)/(2*(2*p-1)**2)
        assert measured>0 and abs(measured-predicted)<mp.mpf('1e-10')
    err=mp.mpf(0)
    for p in [mp.mpf('.25'),mp.mpf('1.25'),mp.mpf(3),star,mp.mpf('4.189'),mp.mpf('5')]:
        for c in map(mp.mpf,['0.25','0.994','1']):
            err=max(err,abs(g(p,c)-quad(p,c)))
    out['max_discrepancy_quadrature_18_cases']=str(err)
    assert err<mp.mpf('1e-42')
    root=mp.findroot(lambda p:gap(p,2),(4,5),solver='secant')
    out['integer_d2_numerical_zero']=str(root)
    out['d2_values']={str(p):str(gap(p,2)) for p in map(mp.mpf,[3,4,'4.189',5])}
    assert abs(gap(root,2))<mp.mpf('1e-48')
    assert gap(mp.mpf(4),2)>0>gap(mp.mpf(5),2)
    print(json.dumps(out,indent=2))
if __name__=='__main__':
    run()

