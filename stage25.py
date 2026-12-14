"""Search p-adic lattice points whose powered terms nearly cancel."""
from hashlib import blake2s
import json
from math import gcd,log10
import random

from gmpy2 import iroot
from sympy import nextprime,prevprime

from runner import FLOOR,RUN,add,connection,prefix,trial_primes
from stage24 import COEFFICIENTS,representation

PRIMES=trial_primes(701)

def add_targeted(db):
    added=set()
    for a,b,c,fa,fb,fc in db.execute("""SELECT a,b,c,a_factors,b_factors,c_factors
        FROM audit WHERE CAST(quality AS REAL)>=1.36 ORDER BY CAST(quality AS REAL) DESC LIMIT 110"""):
        a,b,c=map(int,(a,b,c))
        a_factors,b_factors,c_factors=map(json.loads,(fa,fb,fc))
        maximum=max(2*FLOOR,min(2*c,10**34))
        forced=sorted(((p**e,p,e) for p,e in a_factors if p<20000),reverse=True)
        if a*32>=c or not forced:
            continue
        for degree in (2,3,4,5,6,7):
            left,lr,x,_=representation(b_factors,degree)
            right,rr,y,_=representation(c_factors,degree)
            if min(x,y)<4 or max(left,right)>=2**64 or max(lr,rr)>=2**32:
                continue
            relative=min(300000000,max(8,degree*c//(3*a)))
            for index,(_,p,_) in enumerate(forced[:2]):
                second=next((item for item in forced if item[1]!=p),None)
                for divisor in (relative,max(8,relative//8),max(8,relative//64)):
                    for secondary in (False,True):
                        if secondary:
                            if not second:
                                continue
                            _,q,exponent=second
                            exponent=min(6,exponent)
                            if (q**exponent)*p>=2**64:
                                continue
                        else:
                            q=exponent=0
                        density=96 if not index else 48
                        added.add((left,lr,right,rr,p,degree,maximum,density,q,exponent,divisor))
    for args in sorted(added):
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"padic-diagonal-target-{key}",prefix("padic-diagonal-cell","none",1.33,1301)+list(args))
    return len(added)

def add_neighbors(db):
    cells=set()
    for a,b,c,fa,fb,fc in db.execute("""SELECT a,b,c,a_factors,b_factors,c_factors
        FROM audit WHERE CAST(quality AS REAL)>=1.38 ORDER BY CAST(quality AS REAL) DESC LIMIT 80"""):
        a,b,c=map(int,(a,b,c))
        if a*48>=c:
            continue
        a_factors,b_factors,c_factors=map(json.loads,(fa,fb,fc))
        maximum=max(2*FLOOR,min(3*c,10**34))
        forced=sorted(((p**e,p,e) for p,e in a_factors if p<10000),reverse=True)
        if not forced:
            continue
        p=forced[0][1]
        for degree in (2,3,4,5,7):
            left,lr,x,left_remainder=representation(b_factors,degree)
            right,rr,y,right_remainder=representation(c_factors,degree)
            if min(x,y)<12 or max(left,right)>=2**64 or max(lr,rr)>=2**32:
                continue
            divisor=min(100000000,max(48,degree*c//(25*a)))
            other_prime=int(prevprime(p)) if p>2 else 3
            for q in (other_prime,int(nextprime(p))):
                if gcd(lr*rr,q)==1:
                    cells.add((left,lr,right,rr,q,degree,maximum,192,0,0,divisor))
            for value,radical,factors,fixed,fixed_radical in (
                    (left,lr,left_remainder,right,rr),(right,rr,right_remainder,left,lr)):
                for prime,e in factors[-2:]:
                    lower=int(prevprime(prime)) if prime>2 else 3
                    for q in (lower,int(nextprime(prime)),int(nextprime(nextprime(prime)))):
                        if gcd(radical*fixed_radical*p,q)!=1:
                            continue
                        revised=value//prime**e*q**e
                        support=radical//prime*q
                        if revised<2**64 and support<2**32:
                            cells.add((revised,support,fixed,fixed_radical,p,degree,maximum,320,0,0,divisor))
    for args in sorted(cells):
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"padic-diagonal-neighbor-{key}",prefix("padic-diagonal-cell","none",1.33,1301)+list(args))
    return len(cells)

def add_random(db,rng,requested,name):
    for i in range(requested):
        p,q=rng.sample(PRIMES[:rng.choice((14,28,45,70))],2)
        degree=rng.choice((2,3,3,3,4,4,5,6,7))
        height=rng.choice((22,22,23,24,25,26,27,29,31))
        if degree==2:
            height=min(height,26)
        start=rng.choice((1,10,25,40,65,100,145,180,240,310))
        width=rng.choice((9,14,21,32))
        cap=rng.choice((256,430,650,975,1380))+start
        divisor=rng.choice((256,1024,4096,16384,65536,262144,1048576,8388608))
        density=rng.choice((48,96,192,384))
        if i%3==0:
            q=exponent=0
        else:
            box_area=2*height/degree-log10(divisor)-log10(density)
            exponent=max(2,min(12,round(max(0,box_area)*rng.uniform(.2,.6)/log10(q))))
        mode="padic-diagonal" if i%8 else "padic-diagonal-factor"
        if i%4==3 and COEFFICIENTS.exists():
            mode="padic-diagonal-sweep-factor" if i%12==3 else "padic-diagonal-sweep"
            add(db,f"{name}-{i:03}",prefix(mode,COEFFICIENTS.name,1.34,1301)+
                [rng.getrandbits(64),48000,p,degree,10**height,density,q,exponent,divisor])
        else:
            add(db,f"{name}-{i:03}",prefix(mode,"none",1.34,1301)+
                [start,start+width,cap,p,degree,10**height,density,q,exponent,divisor])
    return requested

def add_power_cf(db,rng,requested,name):
    pools=[p for p in (COEFFICIENTS.name,"rootcol-coeff-20.bin","squareful-lower.bin")
           if (RUN/"pools"/p).is_file()]
    if not pools:
        return 0
    for i in range(requested):
        degree=rng.choice((2,3,3,3,4,4,5,6,7))
        height=rng.choice((22,22,23,24,25,26,27,29,31))
        if degree==2:
            height=min(height,27)
        mode="power-cf-factor" if i%4 else "power-cf"
        add(db,f"{name}-{i:03}",prefix(mode,rng.choice(pools),1.33,1301)+
            [rng.getrandbits(64),125000,degree,10**height])
    return requested

def add_padic_cf(db,rng,requested,name):
    pools=[p for p in (COEFFICIENTS.name,"rootcol-coeff-20.bin","squareful-lower.bin")
           if (RUN/"pools"/p).is_file()]
    if not pools:
        return 0
    for i in range(requested):
        p,q=rng.sample(PRIMES[:rng.choice((12,22,38,64))],2)
        degree=rng.choice((2,3,3,3,4,4,5,6,7))
        height=rng.choice((22,22,23,24,25,26,27,29,31))
        if degree==2:
            height=min(height,27)
        density=rng.choice((24,144,768,4096,32768,262144,1048576,16777216))
        exponent=rng.choice((2,3,4,5,6,8,10))
        if i%3==0:
            q=exponent=0
        while q and q**exponent*p>=2**64:
            exponent-=1
        mode="padic-cf-factor" if i%4 else "padic-cf"
        add(db,f"{name}-{i:04}",prefix(mode,rng.choice(pools),1.33,1301)+
            [rng.getrandbits(64),42000,degree,10**height,p,q,exponent,density])
    return requested

def add_padic_cf_controls(db):
    cells=set()
    for a,b,c,fa,fb,fc in db.execute("""SELECT a,b,c,a_factors,b_factors,c_factors
        FROM audit WHERE CAST(quality AS REAL)>=1.37 ORDER BY CAST(quality AS REAL) DESC LIMIT 90"""):
        a,b,c=map(int,(a,b,c))
        if a*12>=c:
            continue
        a_factors,b_factors,c_factors=map(json.loads,(fa,fb,fc))
        forced=sorted(((p**e,p,e) for p,e in a_factors if p<5000),reverse=True)
        if not forced:
            continue
        maximum=max(2*FLOOR,min(3*c,10**34))
        for degree in (2,3,4,5,7):
            left,lr,x,_=representation(b_factors,degree)
            right,rr,y,_=representation(c_factors,degree)
            if min(x,y)<5 or max(left,right)>=2**64 or max(lr,rr)>=2**32:
                continue
            area=int(iroot(maximum//left,degree)[0])*int(iroot(maximum//right,degree)[0])
            for primary,p,_ in forced[:2]:
                q=f=0
                secondary=1
                if len(forced)>1:
                    _,q,f=next(item for item in forced if item[1]!=p)
                    f=min(f,6)
                    secondary=q**f
                    if secondary*p>=2**64:
                        q=f=0
                        secondary=1
                for q0,f0,second in ((0,0,1),(q,f,secondary)):
                    modulus=min(primary,(2**64-1)//second)
                    central=max(1,min(10**14,area//(modulus*second)))
                    for spread in (1,8,64):
                        cells.add((left,lr,right,rr,p,degree,maximum,q0,f0,central*spread))
    for args in sorted(cells):
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add(db,f"padic-cf-target-{key}",prefix("padic-cf-cell-factor","none",1.33,1301)+list(args))
    return len(cells)

if __name__=="__main__":
    with connection() as db:
        print("Targeted narrow p-adic strips",add_targeted(db))
        print("Nearby coefficients and prime powers",add_neighbors(db))
        print("Randomized narrow p-adic strips",
              add_random(db,random.Random(55267876211),240,"padic-diagonal-pilot"))
