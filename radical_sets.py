"""Enumerate exact S-unit equations using continuously expanding prime sets."""
from itertools import zip_longest
import json
import math
import random
from sympy import nextprime, prevprime, primerange

from runner import FLOOR,add,connection,trial_primes

def enqueue_support(db,support,lo,hi,tag,previous):
    n=3**len(support)
    width=300 if len(support)>11 else 550 if len(support)>=9 else 1500
    name=f"mandatory-target-{tag}-{hi}" if previous else f"mandatory-{tag}"
    for start in range(0,n,width):
        add(db,f"{name}-{start:06}",["mandatory-support","none",lo,1.49999999,7,
            hi,start,min(n,start+width),*support])
    db.execute("INSERT OR REPLACE INTO explored_support VALUES (?,?)",(tag,str(hi)))

def sample_set(rng,large,small):
    draw=rng.choices((7,8,9,10),(1,2,3,4))[0]
    support={2}
    p=rng.choices(large,weights=[int(p)**-.85 for p in large])[0]
    support.add(int(p))
    while len(support)<draw:
        support.add(rng.choices(small,weights=[1/p**.92 for p in small])[0])
    return tuple(sorted(support))

def add_wave(db,epoch,requested):
    rng=random.Random(792851379343+epoch*72396511331)
    maximum_prime=min(63500,1200+epoch*71)
    large=list(map(int,primerange(59,maximum_prime)))
    small=trial_primes(523)
    db.execute("CREATE TABLE IF NOT EXISTS explored_support(tag TEXT PRIMARY KEY, stretch TEXT)")
    prior={row[0] for row in db.execute("SELECT tag FROM explored_support")}
    count=0
    for _ in range(requested*15):
        support=sample_set(rng,large,small)
        tag="-".join(map(str,support))
        if tag in prior:
            continue
        r=math.prod(support)
        exponent=math.log10(r)
        if exponent<11.6 or exponent>16.8:
            continue
        hi=min(10**26,max(10**23,10**math.ceil(1.5*exponent+1.7)))
        lower=max(FLOOR,math.isqrt(r**3))
        if hi<=lower:
            continue
        enqueue_support(db,support,lower,hi,tag,0)
        prior.add(tag)
        count+=1
        if count==requested:
            break
    db.commit()
    return count

def add_targeted(db,requested,min_support=6,max_support=11,max_c=10**28):
    if not db.execute("SELECT 1 FROM sqlite_master WHERE name='audit'").fetchone():
        return 0
    db.execute("CREATE TABLE IF NOT EXISTS explored_support(tag TEXT PRIMARY KEY, stretch TEXT)")
    covered={tag:int(hi) for tag,hi in db.execute("SELECT tag,stretch FROM explored_support")}
    groups=[]
    for known,limit in ((0,14),(1,20)):
        groups.append(db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
            WHERE in_catalogue=? AND CAST(quality AS REAL)>=1.37
            ORDER BY CAST(quality AS REAL) DESC LIMIT ?""",(known,limit)).fetchall())
    seeds=[seed for pair in zip_longest(*groups) for seed in pair if seed is not None]
    families=[]
    for c,*factors in seeds:
        support=tuple(sorted({p for side in factors for p,_ in json.loads(side)}))
        if not min_support<=len(support)<=max_support or support[-1]>=2**32:
            continue
        alternatives=[(support,int(c))]
        for p in reversed(support[-3:] if len(support)<=11 else ()):
            reduced=set(support)-{p}
            for q in (int(prevprime(p)),int(nextprime(p))):
                if q<2**32 and q not in reduced:
                    alternatives.append((tuple(sorted(reduced|{q})),int(c)))
            alternatives.append((tuple(sorted(reduced)),int(c)))
        families.append(alternatives)
    count=0
    for row in zip_longest(*families):
        for entry in row:
            if entry is None:
                continue
            support,c=entry
            tag="-".join(map(str,support))
            previous=covered.get(tag,0)
            minimum=max(FLOOR,math.isqrt(math.prod(support)**3))
            hi=min(max_c,max(10**23,24*c,7*minimum))
            lo=max(minimum,previous)
            if hi<=lo:
                continue
            enqueue_support(db,support,lo,hi,tag,previous)
            covered[tag]=hi
            count+=1
            if count==requested:
                db.commit()
                return count
    db.commit()
    return count

if __name__=="__main__":
    print("queued exact radical sets",add_wave(connection(),0,140))
