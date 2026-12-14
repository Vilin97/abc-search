"""Search integer projections of additive relations in quadratic rings."""
import argparse
from itertools import combinations
from math import gcd,log
import random
import sys
import time

from algebraic_cf import radical_estimate
from runner import FLOOR

def mul(a,b,t,d):
    x,y=a
    z,w=b
    return x*z+d*y*w,x*w+y*z+t*y*w

def power(a,e,t,d):
    result=(1,0)
    while e:
        if e&1:
            result=mul(result,a,t,d)
        e>>=1
        if e:
            a=mul(a,a,t,d)
    return result

def scale(a,b):
    return a[0]*b,a[1]*b

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def determinant(a,b):
    return a[0]*b[1]-a[1]*b[0]

def project(triple,u,v,threshold):
    values=sorted(abs(a*u+b*v) for a,b in triple)
    a,b,c=values
    if not a or a+b!=c or c<=FLOOR:
        return
    common=gcd(a,b)
    a,b,c=a//common,b//common,c//common
    if c<=FLOOR or c.bit_length()>174:
        return
    budget=log(c)/threshold
    rad=1
    for x in (a,b,c):
        rad*=radical_estimate(x)
        if log(rad)>budget:
            return
    return a,b,c,rad,log(c)/log(rad)

def known_triples():
    candidates=[]
    for t,d,index in [(1,3,1),(0,2,5),(5,4,6),(1,4,8),(1,13,9),(5,-2,10),(-1,-2,11),(1,1,12)]:
        def P(a,b,e):
            return power((a,b),e,t,d)
        def M(*terms):
            result=(1,0)
            for term in terms:
                result=mul(result,term,t,d)
            return result
        if index==1:
            triple=((0,1),M(P(1,1,10),(-1,1)),scale(P(1,1,5),512))
        elif index==5:
            triple=(P(0,1,17),M(P(1,-1,5),(3,-1)),M(P(1,1,5),(3,1)))
        elif index==6:
            triple=(scale(M(P(1,2,3),P(-13,2,2)),-1),
                    M(P(7,10,10),P(-6,1,17),(-7,-8)),M(P(7,10,7),P(1,1,5),P(-11,2,15)))
        elif index==8:
            triple=(scale(M(P(-5,2,4),P(1,1,5)),-1),M(P(3,2,4),P(-2,1,5)),(243,0))
        elif index==9:
            triple=(M(P(3,1,4),P(1,1,3)),scale(M(P(-4,1,4),P(-2,1,3)),-1),(3*7**6,0))
        elif index==10:
            triple=(M(P(-1,2,8),P(-4,1,5)),scale(P(-1,1,5),-1),scale(P(-1,2,4),243))
        elif index==11:
            triple=((1,-2),P(1,-1,13),P(0,1,13))
        else:
            triple=(scale((1,-2),144),P(0,1,12),P(1,-1,12))
        if add(triple[0],triple[1])==triple[2]:
            candidates.append((t,d,(triple[0],triple[1],scale(triple[2],-1))))
    return candidates

def gauss(triple,modulus,residue):
    def dot(a,b):
        return sum((x*a[0]+y*a[1])*(x*b[0]+y*b[1]) for x,y in triple)
    a,b=(0,modulus),(1,residue)
    for _ in range(160):
        aa=dot(a,a)
        if dot(b,b)<aa:
            a,b=b,a
            aa=dot(a,a)
        if not aa:
            break
        ab=dot(a,b)
        if 2*abs(ab)<=aa:
            break
        q=(2*ab+aa)//(2*aa)
        candidate=(b[0]-q*a[0],b[1]-q*a[1])
        if dot(candidate,candidate)>=dot(b,b):
            break
        b=candidate
    return a,b

def algebraic_projections(seed,trials,threshold):
    from sympy import factorint
    rng=random.Random(seed)
    seeds=[]
    for t,d,terms in known_triples():
        congruences=[]
        for u,v in terms:
            g=gcd(u,v)
            if not g:
                continue
            u,v=u//g,v//g
            norm=abs(u*u+t*u*v-d*v*v)
            for p0,e0 in factorint(norm).items():
                p,e=int(p0),int(e0)
                if p<100000 and e>1 and v%p:
                    m=p**e
                    congruences.append((p,e,m,(-u*pow(v,-1,m))%m))
        seeds.append((terms,congruences))
    evaluated=reported=0
    since=time.monotonic()
    for terms,congruences in seeds:
        for r in range(1,len(congruences)+1):
            for chosen in combinations(congruences,r):
                modulus,residue=1,0
                for p,e,m,root in chosen:
                    if modulus%p==0:
                        continue
                    residue+=modulus*((root-residue)*pow(modulus,-1,m)%m)
                    modulus*=m
                a,b=gauss(terms,modulus,residue)
                for j in range(1,12):
                    for k in range(-14,15):
                        if gcd(j,k)!=1:
                            continue
                        result=project(terms,j*a[0]+k*b[0],j*a[1]+k*b[1],threshold)
                        evaluated+=1
                        if result:
                            print(*result,"projection",flush=True)
                            reported+=1
    domains=[(1,1),(1,3),(1,4),(0,2),(0,3),(0,5),(0,7),(0,-1),(-1,-2),(5,4),(1,13)]
    for _ in range(trials):
        t,d=rng.choice(domains)
        raw=[]
        for _ in range(3):
            a=(rng.randint(-16,16),rng.randint(-8,8))
            if a==(0,0):
                break
            raw.append(power(a,rng.randint(6,29),t,d))
        if len(raw)!=3:
            continue
        coefficients=(determinant(raw[1],raw[2]),determinant(raw[2],raw[0]),determinant(raw[0],raw[1]))
        if not all(coefficients):
            continue
        common=gcd(*coefficients)
        terms=tuple(scale(a,b//common) for a,b in zip(raw,coefficients))
        for u,v in ((1,0),(0,1),(2,t),(1,1),(1,-1),(rng.randint(1,111),rng.randint(-111,111))):
            evaluated+=1
            result=project(terms,u,v,threshold)
            if result:
                print(*result,"projection",flush=True)
                reported+=1
    print(f"tested {evaluated} reported {reported} seconds {time.monotonic()-since:.6f}",file=sys.stderr,flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("seed",type=int)
    p.add_argument("trials",type=int)
    p.add_argument("quality",type=float)
    args=p.parse_args()
    algebraic_projections(args.seed,args.trials,args.quality)
