"""Two-variant OLS decisions. Polynomial coefficients are in ascending order.

r = ab + 2 w x/(1+x^2), w=sqrt((1-a^2)(1-b^2)), -1<x<1.
This parametrizes exactly the regular moment interval and rationalizes sqrt(D).
All extrema are evaluated before looking at any matched correlation.
"""
from decimal import Decimal as D, localcontext
from functools import lru_cache
import math
from ._student import critical_decimal

ZERO, ONE = D(0), D(1)
TINY = D("1e-32")
GUARD = D("1e-10")


def number(value):
    x = D(str(value))
    if not x.is_finite():
        raise ValueError("All numeric inputs must be finite.")
    return x


def add(*args):
    out = [ZERO] * max(map(len, args))
    for p in args:
        for i, z in enumerate(p):
            out[i] += z
    return out


def scale(p, s):
    return [v*s for v in p]


def mult(p, q):
    out = [ZERO]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] += a*b
    return out


def deriv(p):
    return [i*p[i] for i in range(1, len(p))]


def val(p, x):
    t = ZERO
    for v in reversed(p):
        t = t*x+v
    return t


def bisect(p, l, h):
    positive = val(p, l)>0
    for _ in range(101):
        m = (l+h)/2
        z = val(p, m)
        if not z:
            return m
        if (z>0)==positive:
            l=m
        else:
            h=m
    return (l+h)/2


def roots(p, l, h):
    """Partition recursively at derivative roots, including even contacts."""
    norm = max(map(abs,p),default=ZERO)
    if not norm:
        return []
    p = [v/norm for v in p]
    while p and abs(p[-1])<TINY:
        p.pop()
    if len(p)<2:
        return []
    if len(p)==2:
        x=-p[0]/p[1]
        return [x] if l<x<h else []
    cuts=[l]+roots(deriv(p),l,h)+[h]
    result=[]
    a=cuts[0]
    for b in cuts[1:]:
        if b<h and abs(val(p,b))<TINY:
            result.append(b)
        if val(p,a)*val(p,b)<0:
            result.append(bisect(p,a,b))
        a=b
    return sorted(set(result))


def marginal_floor(bt, se, bo, seo, df, alpha):
    """Lower bound on the larger absolute endpoint for a regular pair.

    The same inputs as Profile, without an LD restriction. No root search
    over correlations. Only a positive exclusion is informative. For use
    in screening require bound > margin + 1e-10 on the expression scale
    of the replay. No assertion of equivalence follows from a low bound.
    """
    with localcontext() as ctx:
        ctx.prec = 50
        bt,se,bo,seo,n,alpha = map(number,(bt,se,bo,seo,df,alpha))
        if not (2 <= n <= 10000000 and n==int(n) and se>0 and seo>0):
            raise ValueError("Use positive standard errors and integer marginal df.")
        s = (bt*bt+n*se*se).sqrt()
        other = (bo*bo+n*seo*seo).sqrt()
        a,b = abs(bt)/s, abs(bo)/other
        # Reducing k to 1 when necessary can only decrease the radius.
        k = min(ONE,critical_decimal(alpha,int(n)-1)/(n-1).sqrt())
        c = k*n.sqrt()*seo/other
        z = min(ONE,a/b,(ONE-k)*b/c) if b else ZERO
        return s*(c*(ONE+z*z/2)+(ONE-k)*max(ZERO,a-b*z))


class Profile:
    """Outer moment domain restricted to user bounds. df is the marginal df."""
    def __init__(self, bt, se, bo, seo, df, alpha, lower=-1, upper=1, sense=0):
        with localcontext() as ctx:
            ctx.prec=50
            bt,se,bo,seo,n,alpha,l,h=map(number,(bt,se,bo,seo,df,alpha,lower,upper))
            if not (n==int(n) and 2<=n<=10000000 and se>0 and seo>0 and
                    D("1e-12")<=alpha<D(1) and -1<=l<=h<=1 and sense in (-1,0,1)):
                raise ValueError("Check positive SE, integer marginal df, local alpha, bounds and direction.")
            s=(bt*bt+n*se*se).sqrt()
            a=bt/s
            b=bo/(bo*bo+n*seo*seo).sqrt()
            self.s,self.a,self.b,self.n=s,a,b,n
            self.center=a*b
            self.w=((1-a*a)*(1-b*b)).sqrt()
            if self.w<D("1e-12"):
                raise ArithmeticError("Marginal design too close to singularity.")
            self.tau=critical_decimal(alpha,int(n)-1)/(n-1).sqrt()
            self.lo=max(l,self.center-self.w)
            self.hi=min(h,self.center+self.w)
            if self.lo>self.hi or self.hi<=self.center-self.w or self.lo>=self.center+self.w:
                raise ValueError("No regular correlation compatible with the moments and supplied bounds.")
            self.left=self.lo>self.center-self.w
            self.right=self.hi<self.center+self.w
            self.xl=self.x(self.lo) if self.left else -ONE
            self.xh=self.x(self.hi) if self.right else ONE
            self.sense=sense
            # On each side of the absolute-value kink, d=N/H.
            g=[ONE,ZERO,ONE]
            r=[a*b,2*self.w,a*b]
            u=add(scale(g,a),scale(r,-b))
            self.den=add(mult(g,g),scale(mult(r,r),-1))
            t=self.tau*self.w
            self.parts=[]
            cuts=[self.xl,self.xh]
            if not sense and b and self.lo<a/b<self.hi:
                cuts.insert(1,self.x(a/b))
            for left,right in zip(cuts,cuts[1:]):
                sign=-sense if sense else (1 if val(u,(left+right)/2)>=0 else -1)
                num=scale(mult(g,add(scale(u,sign),[t,ZERO,-t])),s)
                poly=add(mult(deriv(num),self.den),scale(mult(num,deriv(self.den)),-1))
                pts=[left]+roots(poly,left,right)+[right]
                self.parts.append((num,pts))
            self.nodes=sorted(set(x for _,pts in self.parts for x in pts))
            values=[(self.radius(x),x) for x in self.nodes]
            self.m=min(z for z,x in values)
            self.M=max(z for z,x in values)
            self.m_at=any(self.inside(x) and z==self.m for z,x in values)
            self.M_at=any(self.inside(x) and z==self.M for z,x in values)
            self.argmin=next(self.r(x) for z,x in values if z==self.m)
            self.argmax=next(self.r(x) for z,x in values if z==self.M)

    def inside(self,x):
        return -1<x<1

    def x(self,r):
        z=(r-self.center)/self.w
        return z/(1+max(ZERO,1-z*z).sqrt())

    def r(self,x):
        if x==self.xl:
            return self.lo
        if x==self.xh:
            return self.hi
        return self.center+2*self.w*x/(1+x*x)

    def radius(self,x):
        r=self.r(x)
        if abs(r)==1:
            return D("Infinity")
        u=self.a-r*self.b
        v=-self.sense*u if self.sense else abs(u)
        return self.s*(v+self.tau*self.w*(1-x*x)/(1+x*x))/(1-r*r)

    def action(self,d):
        """The mathematical state, including attainment, before numerical guards."""
        if d<=self.m:
            return "X"
        if d>self.M or (d==self.M and not self.M_at):
            return "A"
        return "Q"

    def support(self,d):
        """Numerically guarded strict support in r. Contacts require direct review."""
        with localcontext() as ctx:
            ctx.prec=50
            d=number(d)
            for x in self.nodes:
                v=self.radius(x)
                if v.is_finite() and abs(v-d)<=GUARD*max(ONE,abs(d),abs(v)):
                    return "F",[]
            state=self.action(d)
            if state=="X":
                return state,[]
            if state=="A":
                return state,[(self.lo,self.hi,self.left,self.right)]
            crossing=[]
            for num,pts in self.parts:
                p=add(num,scale(self.den,-d))
                for l,h in zip(pts,pts[1:]):
                    if (self.radius(l)<d)!=(self.radius(h)<d):
                        # A singular endpoint can give 0/0 in the polynomial.
                        ok=self.radius(l)<d
                        for _ in range(100):
                            mid=(l+h)/2
                            if (val(p,mid)<0)==ok:
                                l=mid
                            else:
                                h=mid
                        crossing.append((l+h)/2)
            cuts=[self.xl]+sorted(crossing)+[self.xh]
            J=[]
            for l,h in zip(cuts,cuts[1:]):
                if self.r(h)-self.r(l)<D("1e-14"):
                    return "F",[]
                if self.radius((l+h)/2)<d:
                    J.append((self.r(l),self.r(h),l==self.xl and self.left,h==self.xh and self.right))
            if not J or not crossing:
                return "F",[]
            return state,J
