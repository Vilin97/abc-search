"""Schedule mixed-degree p-adic searches around known and sampled coefficients."""
from functools import lru_cache
from hashlib import blake2s
from itertools import permutations
import json
from math import gcd,log10,prod
import random
from struct import Struct

from gmpy2 import iroot
from sympy import nextprime,prevprime

from refine import binary_index
from runner import FLOOR,RUN,add,connection,prefix,trial_primes

COEFFICIENTS=RUN/"pools"/"padic-coefficients.bin"
RECORD=Struct("<QQI")
DEGREES=((3,2),(3,2),(3,2),(4,3),(5,2),(5,3),(7,2))

def representation(factors,degree):
    remainder=[(p,e%degree) for p,e in factors if e%degree]
    return (prod(p**e for p,e in remainder),prod(p for p,e in remainder),
            prod(p**(e//degree) for p,e in factors),remainder)

def target_cells(db):
    cells=set()
    for row in db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
        WHERE CAST(quality AS REAL)>=1.38 ORDER BY CAST(quality AS REAL) DESC LIMIT 48"""):
        c,*sides=row
        factors=list(map(json.loads,sides))
        maximum=max(2*FLOOR,min(10**34,2*int(c)))
        for i,j,k in permutations(range(3)):
            forced=sorted(((p**e,p,e) for p,e in factors[k] if p<=12001),reverse=True)
            if not forced:
                continue
            for m,n in set(DEGREES):
                a,ar,x,support=representation(factors[i],m)
                b,br,y,_=representation(factors[j],n)
                if x<32 or y<32 or max(a,b)>=2**64 or max(ar,br)>=2**32:
                    continue
                xmax=int(iroot(maximum//a,m)[0])
                ymax=int(iroot(maximum//b,n)[0])
                for pick,(_,p,e) in enumerate(forced[:2]):
                    second=next((item for item in forced if item[1]!=p),None)
                    q,f=(second[1],min(second[2],8)) if second else (0,0)
                    while q and q**f*p>=2**64:
                        f-=1
                        if not f: q=0
                    for extra in (0,2):
                        exponent=e-extra
                        auxiliary=q**f if q else 1
                        while exponent>0 and p**exponent*auxiliary>=2**64:
                            exponent-=1
                        if exponent<1 or p**exponent*auxiliary*32<ymax:
                            continue
                        span=18000 if not extra and not pick else 36000
                        start=max(1,x-span)
                        end=min(xmax+1,x+span+1)
                        if end<=start:
                            continue
                        cells.add((a,ar,b,br,m,n,p,exponent,q,f,start,end,maximum))
                        if not extra and not pick and support:
                            prime,e0=max(support)
                            for changed in (int(prevprime(prime)) if prime>2 else 3,int(nextprime(prime))):
                                if any(changed==s for s,g in support) or br%changed==0 or changed in (p,q):
                                    continue
                                value=a//prime**e0*changed**e0
                                rad=ar//prime*changed
                                if value<2**64 and rad<2**32:
                                    cells.add((value,rad,b,br,m,n,p,exponent,q,f,start,end,maximum))
    return cells

def add_targeted(db):
    cells=target_cells(db)
    for args in sorted(cells):
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"mixed-padic-target-{key}",prefix("mixed-padic","none",1.33,1103)+list(args))
    return len(cells)

@lru_cache(maxsize=1)
def coefficient_bands():
    output=[]
    for exponent in range(19):
        lo=binary_index(COEFFICIENTS,10**exponent)
        hi=binary_index(COEFFICIENTS,10**(exponent+1))
        if lo<hi:
            output.append((lo,hi))
    return output

def add_random(db,rng,requested,name,quality):
    if not COEFFICIENTS.exists():
        return 0
    ps=trial_primes(373)
    bands=coefficient_bands()
    count=0
    with COEFFICIENTS.open("rb") as file:
        def draw():
            lo,hi=rng.choice(bands)
            file.seek(RECORD.size*rng.randrange(lo,hi))
            a,b,r=RECORD.unpack(file.read(RECORD.size))
            return (b<<64)|a,r
        for i in range(requested*8):
            a,ar=draw()
            b,br=draw()
            if gcd(ar,br)!=1:
                continue
            m,n=rng.choice(DEGREES)
            maximum=10**rng.choice((22,23,24,25,27,29,31,33))
            xmax=int(iroot(maximum//a,m)[0])
            ymax=int(iroot(maximum//b,n)[0])
            if min(xmax,ymax)<64: continue
            p,q=rng.sample(ps[:rng.choice((16,32,len(ps)))],2)
            if ar*br%p==0 or ar*br%q==0:
                continue
            target=log10(ymax)+rng.uniform(-1.1,1.0)
            f=max(2,round(target*rng.uniform(.22,.55)/log10(q))) if i%3 else 0
            if not f: q=0
            auxiliary=q**f if q else 1
            e=max(2,round((target-log10(auxiliary))/log10(p)))
            modulus=p**e*auxiliary
            if not 8<=modulus<2**64 or modulus*32<ymax:
                continue
            width=min(xmax,rng.choice((32000,64000,128000,240000)))
            lo=rng.randint(1,max(1,xmax-width+1))
            mode="mixed-padic-factor" if i%5==0 else "mixed-padic"
            add(db,f"{name}-{count:03}",prefix(mode,"none",quality,1103)+
                [a,ar,b,br,m,n,p,e,q,f,lo,min(xmax+1,lo+width),maximum])
            count+=1
            if count==requested:
                break
    return count

if __name__=="__main__":
    with connection() as db:
        print('Mixed-power targeted cells',add_targeted(db))
        print('Mixed-power randomized cells',add_random(db,random.Random(9979817431),240,'mixed-padic-pilot',1.33))
