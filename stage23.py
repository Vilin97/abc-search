"""Checkpoint modular collisions of two factored anchor multiples."""
from hashlib import blake2s
from itertools import combinations
import json
import math
import random

from sympy import nextprime,prevprime

from runner import FLOOR,RUN,add,connection,prefix,trial_primes

POOL="anchor-coefficients.bin"

def anchors(side):
    repeated=sorted(((p**e,p,e) for p,e in side if e>=2),reverse=True)
    out=[]
    for width in (1,2):
        for chosen in combinations(repeated[:4],width):
            radical=math.prod(p for _,p,e in chosen)
            if radical>=2**32: continue
            for drop in (0,1,2):
                power=math.prod(p**max(1,e-drop) for _,p,e in chosen)
                if power>=10**4:
                    out.append((power,radical))
    if repeated:
        _,p,e=repeated[0]
        for q in (int(nextprime(p)),int(prevprime(p)) if p>2 else 3):
            if q<2**32:
                out.append((q**e,q))
    return list(dict.fromkeys(out))

def add_targeted(db,rng):
    records=[]
    for known in (1,0):
        records.extend(db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
            WHERE in_catalogue=? AND CAST(quality AS REAL)>=1.37
            ORDER BY CAST(quality AS REAL) DESC LIMIT 30""",(known,)))
    cells=set()
    for c_str,*data in records:
        maximum=max(2*FLOOR,min(10**33,3*int(c_str)))
        factors=list(map(json.loads,data))
        choices=list(map(anchors,factors))
        for i,j in combinations(range(3),2):
            supported=[]
            moduli=[(m,r) for m,r in choices[3-i-j] if 2*10**8<=m<2**64]
            if not moduli:
                continue
            for a,ar in choices[i]:
                if a>=maximum: continue
                for b,br in choices[j]:
                    if b>=maximum or math.gcd(ar,br)!=1: continue
                    left,right=sorted(((a,ar),(b,br)))
                    for modulus,rad in moduli:
                        if math.gcd(ar*br,rad)==1:
                            supported.append((*left,*right,modulus,rad,maximum))
            if supported:
                cells.add(supported[0])
                cells.update(rng.sample(supported,min(10,len(supported))))
    for args in sorted(cells):
        mode="anchor-cross-factor" if args[4]>=10**9 or rng.randrange(3)==0 else "anchor-cross"
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"anchor-cross-target-{key}",prefix(mode,POOL,1.33,1103)+list(args))
    return len(cells)

def add_random(db,rng,requested,name,quality):
    ps=trial_primes(389)
    count=0
    for i in range(requested):
        p,q,r,s=rng.sample(ps[:rng.choice((16,38,len(ps)))],4)
        digits=rng.choice((22,23,24,25,27,30,33))
        a=p**max(2,round((digits-rng.uniform(4,14))/math.log10(p)))
        b=q**max(2,round((digits-rng.uniform(3,11))/math.log10(q)))
        ar=p
        modulus=r**max(2,round(rng.uniform(8.5,14)/math.log10(r)))
        mod_rad=r
        if i%4==0:
            a*=s*s
            ar*=s
        else:
            modulus*=s**rng.randint(2,4)
            mod_rad*=s
        if modulus<2**64 and max(a,b)<10**digits:
            mode="anchor-cross-factor" if i%3==0 else "anchor-cross"
            add(db,f"{name}-{i:03}",prefix(mode,POOL,quality,1103)+
                [a,ar,b,q,modulus,mod_rad,10**digits])
            count+=1
    return count

def power_anchors(factors):
    shapes=set()
    for degree in (2,3,4,5,6):
        core=[(p,e-e%degree) for p,e in factors if e>=degree]
        if not core:
            continue
        value=math.prod(p**e for p,e in core)
        radical=math.prod(p for p,e in core)
        if value>=10**6 and radical<2**32:
            p,e=max(core,key=lambda term:term[0]**term[1])
            shapes.add((value,radical))
            for d in (-2,-1,1,2):
                if e+d<2:
                    continue
                adjusted=value*p**d if d>0 else value//p**(-d)
                if adjusted>=10**6:
                    shapes.add((adjusted,radical))
            for q in (int(nextprime(p)),int(prevprime(p)) if p>2 else 3):
                if radical%q:
                    support=radical//p*q
                    if support<2**32:
                        shapes.add((value//p**e*q**e,support))
    return sorted(shapes)

def combined_moduli(factors):
    repeated=sorted(((p,e) for p,e in factors if e>=2),key=lambda term:term[0]**term[1],reverse=True)
    results=set()
    for j,(p,e) in enumerate(repeated[:3]):
        for chosen in (repeated[j+1:j+2],repeated[j+1:j+3],[]):
            base=math.prod(q**f for q,f in chosen)
            support=p*math.prod(q for q,f in chosen)
            if support>=2**32:
                continue
            for exponent in range(e,max(1,e-5),-1):
                modulus=p**exponent*base
                if 10**6<=modulus<2**64:
                    results.add((modulus,support))
    return sorted(results)

def add_power_anchors(db,rng):
    cells=set()
    for row in db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
        WHERE CAST(quality AS REAL)>=1.37 ORDER BY CAST(quality AS REAL) DESC LIMIT 90"""):
        c,*raw_factors=row
        maximum=max(2*FLOOR,min(3*int(c),10**35))
        sides=list(map(json.loads,raw_factors))
        shapes=list(map(power_anchors,sides))
        for i,j in combinations(range(3),2):
            moduli=combined_moduli(sides[3-i-j])
            if not moduli:
                continue
            for _ in range(12):
                if not shapes[i] or not shapes[j]:
                    break
                a,ar=rng.choice(shapes[i])
                b,br=rng.choice(shapes[j])
                m,mr=rng.choice(moduli)
                if max(a,b)>=maximum or math.gcd(ar,br)!=1 or math.gcd(ar*br,mr)!=1:
                    continue
                left,right=sorted(((a,ar),(b,br)))
                cells.add((*left,*right,m,mr,maximum))
    for args in sorted(cells):
        mode="anchor-cross-factor" if args[4]>=10**8 else "anchor-cross"
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"anchor-cross-power-{key}",prefix(mode,POOL,1.33,1301)+list(args))
    return len(cells)

if __name__=="__main__":
    if not (RUN/"pools"/POOL).exists():
        raise SystemExit("Cannot queue anchored collisions without the factored coefficient pool")
    rng=random.Random(684716005321)
    with connection() as db:
        print("Targeted anchored cells",add_targeted(db,rng),"randomized cells",
              add_random(db,rng,104,"anchor-cross-pilot",1.33))
