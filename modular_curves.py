"""ABC searches from genus-zero modular j parametrizations.

The rational j maps are tabulated in Maier, arXiv:math/0611041.
Here the numerator of j - 1728 is factored as a homogeneous polynomial.
"""
from functools import lru_cache
from itertools import pairwise
from math import gcd,lcm,log,log10,prod
import random
import sys
import time

from runner import FLOOR,trial_primes

FAMILIES={
    5: (
        (((1,10,5),3),),
        (((1,4,-1),2),((1,22,125),1)),
    ),
    7: (
        (((1,13,49),1),((1,5,1),3)),
        (((1,14,63,70,-7),2),),
    ),
    13: (
        (((1,5,13),1),((1,7,20,19,1),3)),
        (((1,6,13),1),((1,10,46,108,122,38,-1),2)),
    ),
}

def homogeneous(coefficients,u,v):
    result=coefficients[0]
    power=v
    for coefficient in coefficients[1:]:
        result=result*u+power*coefficient
        power*=v
    return result

def curve_terms(level,u,v):
    numerator,shifted=FAMILIES[level]
    forms=[homogeneous(coefficients,u,v) for coefficients,_ in (*numerator,*shifted)]
    middle=len(numerator)
    first=1728*u*v**level
    second=prod(z**e for z,(_,e) in zip(forms[middle:],shifted,strict=True))
    third=prod(z**e for z,(_,e) in zip(forms[:middle],numerator,strict=True))
    if first+second!=third:
        raise ValueError("modular parametrization identity failed")
    return (first,second,third),[u,v,*forms]

def lookup(level,u,v,quality,floor=FLOOR):
    from elliptic import seed_radical

    terms,factors=curve_terms(level,u,v)
    a,b,c=sorted(map(abs,terms))
    if not a or c<=floor:
        return
    common=gcd(a,b)
    if c<=floor*common:
        return
    triple=(a//common,b//common,c//common)
    height=log(triple[2])
    budget=height/quality
    radical=prod(gcd(6,n) for n in triple)
    for piece in factors:
        present=prod(gcd(abs(piece),n) for n in triple)
        if present>1:
            radical=lcm(radical,seed_radical(present))
        if log(radical)>budget:
            return
    return *triple,radical,height/log(radical)

@lru_cache(maxsize=20000)
def local_roots(coefficients,p,e):
    if e==1:
        derivative=tuple(c*k for c,k in zip(coefficients,range(len(coefficients)-1,0,-1)))
        return tuple(r for r in range(p) if homogeneous(coefficients,r,1)%p==0 and
                     homogeneous(derivative,r,1)%p)
    old=p**(e-1)
    derivative=tuple(c*k for c,k in zip(coefficients,range(len(coefficients)-1,0,-1)))
    return tuple(r+old*(-(homogeneous(coefficients,r,1)//old)
                        *pow(homogeneous(derivative,r,1),-1,p)%p)
                 for r in local_roots(coefficients,p,e-1))

def combine_conditions(conditions):
    old=1
    roots=[0]
    for modulus,local in conditions:
        inverse=pow(old,-1,modulus)
        roots=[r+old*((s-r)*inverse%modulus) for r in roots for s in local]
        old*=modulus
    return old,roots

@lru_cache(maxsize=3)
def real_slopes(level):
    from sympy import Poly,Rational

    normalized=1<<32
    slopes={0,normalized,-normalized}
    for coefficients,_ in (*FAMILIES[level][0],*FAMILIES[level][1]):
        for (lower,upper),_ in Poly.from_list(coefficients,'x').intervals(eps=Rational(1,1<<38)):
            slopes.add(int(normalized*(lower+upper)/2))
    return sorted(slopes)

def modular_samples(level,seed,trials,width):
    from elliptic import reduce_parameters

    rng=random.Random(seed)
    forms=[coefficients for coefficients,_ in (*FAMILIES[level][0],*FAMILIES[level][1])]
    ps=trial_primes(467)
    eligible={form:[p for p in ps[2:] if local_roots(form,p,1)] for form in forms}
    slopes=real_slopes(level)
    short=[(i,j) for i in range(width+1) for j in range(-width,width+1)
           if (i or j>0) and gcd(i,j)==1]
    for trial in range(trials):
        selected=rng.sample(forms,rng.randint(2,len(forms)))
        digits=rng.uniform(3.2,12.4)*6/(level+1)
        boundaries=[0,*sorted(rng.sample(range(1,19),len(selected)-1)),19]
        heights=[digits*(b-a)/19 for a,b in pairwise(boundaries)]
        rng.shuffle(heights)
        p,q=rng.sample(ps[:18],2)
        u_factor=p**rng.randint(1,4) if trial%4 else 1
        v_factor=q**rng.randint(1,3) if trial%3 else 1
        used={p,q}
        conditions=[]
        for form,height in zip(selected,heights,strict=True):
            choices=[q for q in eligible[form][:rng.choice((11,22,45,90))] if q not in used]
            prime=rng.choice(choices)
            used.add(prime)
            exponent=max(2,round(height/log10(prime)))
            conditions.append((prime**exponent,local_roots(form,prime,exponent)))
        modulus,roots=combine_conditions(conditions)
        ratio=v_factor*pow(u_factor,-1,modulus)%modulus
        slope=rng.choice(slopes)
        weight=rng.choice((1,1,6,36,324))
        for root in roots:
            a,b=reduce_parameters(modulus,root*ratio%modulus,u_factor,v_factor,slope,weight)
            for i,j in short:
                u,v=i*a[0]+j*b[0],i*a[1]+j*b[1]
                if not u or not v or gcd(u,v)!=1:
                    continue
                if v<0:
                    u,v=-u,-v
                yield u,v

def grid(start,end,height):
    for v in range(max(1,start),end):
        for u in range(1,height+1):
            if gcd(u,v)==1:
                yield u,v
                yield -u,v

def run(level,parameters,quality,also_isogenous):
    since=time.monotonic()
    tested=reported=0
    for u,v in parameters:
        cases=[(u,v)]
        if also_isogenous:
            partner=level**(12//(level-1))*v
            common=gcd(partner,u)
            cases.append((partner//common,u//common))
        for x,y in cases:
            tested+=1
            row=lookup(level,x,y,quality)
            if row:
                print(*row,f"modular-j{level}",flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-since:.6f}",file=sys.stderr,flush=True)
