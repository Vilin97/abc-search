"""Search powered relations with Chinese remainder products beyond 64 bits."""
from hashlib import blake2s
from itertools import combinations
import json
from math import gcd,prod
import random

from gmpy2 import iroot
from sympy import factorint,isprime,nextprime

from runner import FLOOR,add,connection,prefix
from stage24 import COEFFICIENTS,representation

def seeds(db):
    seen=set()
    for c,a,b,z in db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
        WHERE CAST(quality AS REAL)>=1.34 ORDER BY CAST(quality AS REAL) DESC LIMIT 110"""):
        factors=list(map(json.loads,(a,b,z)))
        seen.add(tuple(prod(p**e for p,e in side) for side in factors))
        yield int(c),factors
    # Supplement the local audit with Benne de Weger's approximation-gain tables.
    from runner import ROOT
    table=ROOT/"sources"/"de-weger-gain-specialcases.txt"
    if not table.exists():
        return
    for line in table.read_text().splitlines():
        row=line.split()
        triple=tuple(map(int,row[-3:]))
        if triple in seen:
            continue
        factors=[sorted((int(p),int(e)) for p,e in factorint(x,limit=24000).items())
                 for x in triple]
        if all(isprime(p) for side in factors for p,e in side):
            seen.add(triple)
            yield triple[2],factors

def modulus_shapes(side):
    ranked=sorted(side,key=lambda t:t[0]**t[1],reverse=True)
    supported=[]
    for p,e in ranked:
        if p>150000:
            continue
        while e and p**e>=2**64:
            e-=1
        if e:
            supported.append((p,e))
    shapes=set()
    for width in (2,3,4):
        for selected in combinations(supported[:5],width):
            exact=tuple(sorted(selected))
            shapes.add(exact)
            p,e=selected[0]
            for drop in (1,3):
                if e>drop:
                    shapes.add(tuple(sorted(((p,e-drop),*selected[1:]))))
    return sorted(shapes)

def add_targeted(db,rng):
    cells=set()
    for c,sides in seeds(db):
        maximum=max(2*FLOOR,min(10**36,4*c))
        if c>maximum:
            continue
        for i,j in combinations(range(3),2):
            forced=modulus_shapes(sides[3-i-j])
            if not forced:
                continue
            for degree in (2,3,4,5,7,9):
                a,ar,x,residual=representation(sides[i],degree)
                b,br,y,_=representation(sides[j],degree)
                if min(x,y)<3 or max(ar,br)>=2**32:
                    continue
                area=int(iroot(maximum//a,degree)[0])*int(iroot(maximum//b,degree)[0])
                eligible=[]
                for shape in forced:
                    m=prod(p**e for p,e in shape)
                    if m<2**64 and len(shape)<3:
                        continue
                    if m>2**120 or area//m>180000:
                        continue
                    eligible.append(shape)
                for shape in rng.sample(eligible,min(8,len(eligible))):
                    cells.add((a,ar,b,br,degree,maximum,shape))
                    if len(residual) and rng.randrange(3)==0:
                        p,e=max(residual)
                        q=int(nextprime(p))
                        forbidden=ar*br*prod(s for s,f in shape)
                        changed=a//p**e*q**e
                        radical=ar//p*q
                        if gcd(forbidden,q)==1 and radical<2**32 and changed<=maximum:
                            cells.add((changed,radical,b,br,degree,maximum,shape))
    for a,ar,b,br,degree,maximum,shape in sorted(cells):
        args=(a,ar,b,br,degree,maximum,*(f"{p}:{e}" for p,e in shape))
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"wide-padic-target-{key}",prefix("wide-padic-cell-factor","none",1.33,1301)+list(args))
    return len(cells)

def add_random(db,rng,requested,name):
    if not COEFFICIENTS.exists():
        return 0
    for i in range(requested):
        degree=rng.choice((2,2,2,3,3,4,5,7))
        height=rng.choice((22,23,24,25,27,29,31,33,35))
        fields=4 if i%4==0 else 3
        densities=(8,48,160,512,2048)
        coefficient_cap=rng.choice((128,512,4096,100000,10000000,10**10))
        mode="wide-padic-factor" if i%4==0 else "wide-padic"
        add(db,f"{name}-{i:04}",prefix(mode,COEFFICIENTS.name,1.33,1301)+
            [rng.getrandbits(64),6500,degree,10**height,fields,rng.choice(densities),coefficient_cap])
    return requested

if __name__=="__main__":
    rng=random.Random(471698352163)
    with connection() as db:
        print("Targeted multi-prime powered cells",add_targeted(db,rng))
        print("Random multi-prime powered shards",add_random(db,rng,176,"wide-padic-pilot"))
