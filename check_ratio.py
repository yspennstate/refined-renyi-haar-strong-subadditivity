"""Compare the Haar entropy profile by quadrature and hypergeometric evaluation."""
import os
for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[key]="1"
import math
import numpy as np
from scipy.special import hyp2f1, digamma, gammaln
from scipy.optimize import brentq
from pathlib import Path
import json
from functools import lru_cache

@lru_cache(None)
def nodes(n):
    theta=np.arange(1,n+1)*np.pi/(n+1)
    return 4*np.sin(theta/2)**2,2*np.sin(theta)**2/(n+1)

def quad(p,t,n=1024):
    """Gauss-Chebyshev II integrates the semicircle representation without p differences."""
    x,weights=nodes(n)
    t=abs(t)
    lam=math.expm1(-t)**2 + math.exp(-t)*x
    mass=weights*lam**(p-1)
    return math.log(mass.sum())-p*np.dot(mass,np.log(lam))/mass.sum()-t

def exact0(p):
    return gammaln(1+2*p)-gammaln(p+1)-gammaln(p+2)-p*(2*digamma(1+2*p)-digamma(p+1)-digamma(p+2))

def hyper(p,t):
    if t==0:return exact0(p)
    c=math.exp(-2*abs(t))
    def f(u):return math.log(hyp2f1(1-u,-u,2,c))
    delta=0.0005
    der=(f(p-2*delta)-8*f(p-delta)+8*f(p+delta)-f(p+2*delta))/(12*delta)
    return f(p)-p*der-abs(t)

def defect(p,a,c,offset,method=quad):
    large=0.5*math.log(a*c)
    small=0.5*math.log(a/c)
    return sum(method(p,offset+d) for d in (small,-small))-sum(method(p,offset+d) for d in (large,-large))

def run():
    pc=2+math.sqrt(3)
    orders=[.05,.25,.5,.8,1,1.1,1.5,2,2.5,3,3.5,pc,3.75,4,4.19,5,8]
    compare=[abs(hyper(p,t)-quad(p,t)) for p in orders for t in [.04,.1,.3,math.log(2),1,3,5]]
    assert max(compare)<2e-7, max(compare)
    identity=max(abs(quad(1,t)+t+math.exp(-2*t)/2) for t in [.02,.1,.3,2.5])
    assert identity<2e-12
    concave={}
    for p in orders:
        if p>pc:continue
        grid=np.linspace(.02,4.02,201)
        slopes=np.diff([quad(p,t) for t in grid])
        curvature=np.diff(slopes)
        assert max(curvature)<0,(p,max(curvature))
        concave[str(p)]=[max(slopes),max(curvature)]
    witnesses={}
    for d in range(2,11):
        def diff(p):return 2*(exact0(p)-quad(p,math.log(d)))
        root=brentq(diff,pc,100,xtol=1e-12)
        witnesses[d]=dict(root=root,below=diff(root-.0001),above=diff(root+.0001))
    test=[]
    for p in [pc,3.8,4,4.18,4.19,4.4,6]:
        rows=[(defect(p,a,c,o),a,c,o) for a in range(2,9) for c in range(2,a+1) for o in np.linspace(0,2.5,51)]
        test.append(dict(p=p,negative=sum(bool(x[0]<-1e-10) for x in rows),minimum=min(rows),size=len(rows)))
    return dict(note="Double precision diagnostics. Finite samples do not certify inequalities or root uniqueness.",max_hyper_error=max(compare),p1_identity_error=identity,positive_half_line_max_increments=concave,integer_balanced_roots=witnesses,integer_steps_offset_grid=test)
if __name__=="__main__":
    data=run()
    Path(__file__).with_suffix(".json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    print(data["max_hyper_error"],data["integer_balanced_roots"][2],data["integer_steps_offset_grid"])
