"""Algebra and finite checks for the sign theorem for individual states.
Run with Python 3 and NumPy. These tests are not part of any proof.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import numpy as np
from pathlib import Path
from fractions import Fraction as F
from math import log,lcm
import json,math
def require(value,why):
    if not value:raise AssertionError(why)
def direct(x,p):
    r=x**p
    w=r/r.sum()
    return -float(w @ np.log(w))
def quadratic(x,p):
    """Return twice the deficit divided by p^2 using the integrated variance."""
    y=np.log(x);out=0.
    for t,g in zip(nodes,weights):
        q=np.exp(p*t*y)
        q/=q.sum()
        out+=g*t*float(q @ (y-q @ y)**2)
    return out
def partial(X,dim,k):
    """Normalized partial trace of a full operator."""
    left=math.prod(dim[:k]);right=math.prod(dim[k+1:])
    T=X.reshape(left,dim[k],right,left,dim[k],right)
    return np.trace(T,axis1=1,axis2=4).reshape(left*right,left*right)/dim[k]
def projection(X,d):
    a,b,c=d
    ab=partial(X,d,2)
    bc=partial(X,d,0)
    middle=partial(ab,[a,b],0)
    U=np.kron(ab,np.eye(c))
    V=np.kron(np.eye(a),bc)
    T=np.kron(np.kron(np.eye(a),middle),np.eye(c))
    return X-U-V+T, [X,ab,bc,middle]
def test_coeffs():
    b=[F(0)];raw=[F(0)];H=F(0)
    for j in range(1,129):
        hh=H+F(1,j)
        raw.append(2*(H+hh)/j/(j+1))
        b.append(F(1,j*(j+1)))
        H=hh
    require(raw[1:3]==[1,F(5,6)] and max(raw)<=1 and sum(b)==F(128,129),'log variance inequalities')
    # Derive coefficients again by two derivatives of the exact recurrence.
    # T_j/T_{j-1}=(j-1-p)(j-p)/(j(j+1)).
    v,w,z=F(1),F(0),F(0)
    for j in range(1,129):
        A=F(j-1,j+1);B=F(1-2*j,j*(j+1));C=F(2,j*(j+1))
        v,w,z=A*v,A*w+B*v,A*z+2*B*w+C*v
        require(v==0 and w==-b[j] and z==raw[j],'differentiated recurrence')
    return dict(checked=128,raw2=str(raw[2]),square_bound=str(sum(b)),margin=str(F(5,6)-2*F(1,3)))
def test_table():
    # Directly compare exp(L*gap) as an exact fraction at p=2.
    def tilted_H(a):
        s=sum(z*z for z in a)
        return s,[(z,2*z*z) for z in a]
    u=[1,2,2,3];v=[3,5]
    L=lcm(sum(z*z for z in u),sum(z*z for z in v))
    def exponent(a):
        s,weights=tilted_H(a)
        return F(s**L,math.prod(i**(w*(L//s)) for i,w in weights))
    r=exponent(v)**2/exponent(u)
    require(r<1,'finite-dimensional counterexample')
    err=2*direct(np.array(v,dtype=float),2)-direct(np.array(u,dtype=float),2)
    require(abs(math.log(float(r))/L-err)<1.e-13,'integer against entropy')
    return dict(unnormalized_table=u,marginal=v,order=2,clearing_factor=L,strict_negative_exact=r<1,gap=err)
def test_perturbation():
    A=np.array([[4.,2.],[2.,1.]])
    v=A.sum(axis=0);T=np.array([[1.,-1.],[-1.,1.]])
    rows=[]
    for p in (.125,.5,.9,1,1.1,2,4.18,6.5):
        R=2.**p
        slope=2*p*p*(R/2-1)*(R/2)*3*math.log(2)/(1+R)**3
        gap=lambda eps:2*direct(v,p)-direct((A+eps*T).ravel(),p)
        step=.0001
        approx=(gap(-2*step)-8*gap(-step)+8*gap(step)-gap(2*step))/(12*step)
        require(abs(approx-slope)<6.e-11 and abs(gap(0))<1.e-14,'classical first variation')
        violation=gap(-math.copysign(1.e-4,p-1))
        require(violation<0 if p!=1 else violation>=0,'both sides of one')
        rows.append([p,slope,approx,violation])
    return rows
nodes,weights=np.polynomial.legendre.leggauss(24)
nodes=.5*(1+nodes)
def test_blocks():
    gen=np.random.default_rng(20261229)
    worst=[0.,0.,0.,0.,0.]
    records=[]
    for a,b,d in ((2,1,2),(2,3,2),(3,2,3),(4,1,5),(3,3,2)):
        dim=(a,b,d);m=a*b*d
        count=0
        for n in (512,4096):
            G=(gen.standard_normal((m,n))+1j*gen.standard_normal((m,n)))/math.sqrt(2*n)
            W=G @ G.conj().T
            Z=W-np.eye(m)
            projected,parts=projection(Z,dim)
            PP=projection(projected,dim)[0]
            worst[0]=max(worst[0],float(np.linalg.norm(PP-projected)))
            lead=float(np.linalg.norm(projected)**2/m)
            incl=[float(np.linalg.norm(x)**2/len(x)) for x in parts]
            worst[1]=max(worst[1],abs(lead-(incl[0]-incl[1]-incl[2]+incl[3])))
            rows=[i*b*d+j for i,j in ((0,0),(0,1),(1,0),(1,1))]
            u,v,w,x=rows
            contr=lambda T:(T[u,u]-T[v,v]-T[w,w]+T[x,x])/2
            worst[2]=max(worst[2],abs(contr(Z)-contr(projected)),abs(projected[u,x]-Z[u,x]),abs(projected[v,w]-Z[v,w]))
            eigs=[np.linalg.eigvalsh(M) for M in parts]
            for p in (1.e-7,.125,1.,2.,4.188812110056):
                values=[]
                for scale in (1.,.5,.25,1./64):
                    eig=[1+scale*y for y in eigs]
                    integrals=[quadratic(y,p) for y in eig]
                    scaled=integrals[0]-integrals[1]-integrals[2]+integrals[3]
                    if p>.01:
                        s=[direct(y,p) for y in eig]
                        entropy=s[1]+s[2]-s[3]-s[0]
                        worst[3]=max(worst[3],abs(entropy-.5*p*p*scaled))
                    values.append(float(scaled/scale**2))
                    count+=1
                # Check the actual cubic error along a fixed covariance ray.
                worst[4]=max(worst[4],abs(values[-1]/lead-1))
                records.append(dict(dim=list(dim),n=n,p=p,lead=lead,scaled=values))
        require(count==40,'test grid')
    require(max(worst[:4])<1.e-11 and worst[4]<.045,'projection or uniform expansion diagnostics')
    return dict(cases=len(records)*4,errors=list(map(float,worst)),rows=records)
if __name__=='__main__':
    r=dict(variance=test_coeffs(),table=test_table(),perturbation=test_perturbation(),blocks=test_blocks())
    out=Path(__file__).with_name('sign-checks.json')
    out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
    print(r['variance'],r['table'],r['blocks']['errors'],r['blocks']['cases'])
