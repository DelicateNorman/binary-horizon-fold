"""Exact rational certificate for the two integrals after the reduction in identities.py."""
from fractions import Fraction as F
from copy import deepcopy

reference=dict(prefactor=["0","0","3/4"],deformation=["0","-2","1"],
               mass="-1/4",loss="1/2",x_squared="1/2",height_squared="2",
               height_sign="-1",curvature_sign="-1")

def verify(c):
    if type(c)!=dict or c.keys()!=reference.keys():return False
    def read(t):
        if type(t)!=str or len(t)>50:raise ValueError(t)
        return F(t)
    def integral(k,coeff):
        row=c[k]
        if type(row)!=list or len(row)!=3:raise ValueError(k)
        a,b,d=map(read,row)
        if (b,2*d)!=coeff:raise ValueError(k)
        return b+d
    try:
        m=integral("prefactor",(0,F(3,2)))+integral("deformation",(-2,2))
        C=read(c["loss"])
        X=read(c["x_squared"])
        # Y(x)=-x-C/x. A positive stationary point has X=x^2=C.
        return (m==read(c["mass"]) and -2*m==C==X and C>0 and
            X*read(c["height_squared"])==(X+C)**2 and
            read(c["height_sign"])==read(c["curvature_sign"])==-1)
    except (ValueError,ZeroDivisionError,TypeError):return False

if __name__=="__main__":
    if not verify(reference):raise ArithmeticError("correct record rejected")
    bad=[]
    for k,v in reference.items():
        d=deepcopy(reference)
        del d[k]
        bad.append(d)
        if isinstance(v,list):
            for i in (1,2):
                d=deepcopy(reference)
                d[k][i]=str(F(v[i])+1)
                bad.append(d)
        else:
            d=deepcopy(reference)
            d[k]=str(-F(v))
            bad.append(d)
    for t in ["1/0","nan",None,True,-.25]:
        bad.append(dict(reference,mass=t))
    bad.append(dict(reference,deformation=["0","0","0"],mass="3/4",loss="-3/2"))
    if any(verify(d) for d in bad):raise ArithmeticError("bad record accepted")
    print("Exact mass, loss and fold coordinates passed.",len(bad),"altered certificates rejected.")
