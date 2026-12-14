"""Certified continued-fraction prefixes of rational power radicals."""
import argparse
from collections import defaultdict
from itertools import islice
from math import gcd,isqrt,lcm,log
from pathlib import Path
import random
import struct
import sys
import time

from gmpy2 import iroot, is_power, mpz, remove
from runner import FLOOR,RUN,trial_primes

TRIAL=trial_primes(613)
SCALE=1<<174

def radical_estimate(value):
    n=mpz(value)
    rad=1
    for p in TRIAL:
        if p*p>n:
            return int(rad*n)
        if n%p==0:
            n,_=remove(n,p)
            rad*=p
    if is_power(n):
        for k in TRIAL:
            if k>=n.bit_length():
                break
            root,exact=iroot(n,k)
            if exact:
                return rad*radical_estimate(int(root))
    return int(rad*n)

def prefix(a,b,k,limit):
    floor,_=iroot((mpz(a)<<174*k)//b,k)
    x0,y0=mpz(0),mpz(1)
    x1,y1=mpz(1),mpz(0)
    left,right=mpz(floor),mpz(floor+1)
    lden=rden=mpz(SCALE)
    for _ in range(limit):
        digit,r=divmod(left,lden)
        other,s=divmod(right,rden)
        if digit!=other:
            break
        x=digit*x1+x0
        y=digit*y1+y0
        if not y or x.bit_length()>65 or y.bit_length()>65:
            break
        if x:
            yield int(x),int(y)
            if digit>=4 and x>x1 and y>y1:
                yield int(x-x1),int(y-y1)
        if not r or not s:
            break
        left,lden,right,rden=rden,s,lden,r
        x0,x1,y0,y1=x1,x,y1,y

def candidate(a,ra,b,rb,k,x,y,quality):
    left=b*x**k
    right=a*y**k
    if max(left,right)<=FLOOR or left==right:
        return
    common=gcd(left,right)
    large=max(left,right)//common
    if large<=FLOOR or large.bit_length()>175:
        return
    rx=gcd(left//common,lcm(rb,radical_estimate(x)))
    ry=gcd(right//common,lcm(ra,radical_estimate(y)))
    bound=log(large)/quality
    rad=rx*ry
    if log(rad)>bound:
        return
    delta=abs(left-right)//common
    rad*=radical_estimate(delta)
    q=log(large)/log(rad)
    if q>=quality:
        small=min(delta,min(left,right)//common)
        return small,large-small,large,rad,q

def run(seed,trials,quality):
    started=time.monotonic()
    groups=defaultdict(list)
    raw=(RUN/"pools"/"surd.bin").read_bytes()
    for lo,hi,rad in struct.iter_unpack("<QQI",raw):
        groups[rad].append(lo+(hi<<64))
    supports=tuple(groups)
    rng=random.Random(seed)
    tested=reported=0
    for _ in range(trials):
        k=rng.choice((3,3,3,4,5,5,6,7,8))
        ra=rng.choice(supports)
        rb=rng.choice(supports) if rng.randrange(4) else 1
        if gcd(ra,rb)!=1:
            continue
        a=rng.choice(groups[ra])
        b=rng.choice(groups[rb]) if rb!=1 else 1
        for x,y in prefix(a,b,k,62):
            if max(x.bit_length(),y.bit_length())*k>196:
                break
            if max(b*x**k,a*y**k)<=FLOOR:
                continue
            tested+=1
            result=candidate(a,ra,b,rb,k,x,y,quality)
            if result:
                print(*result,"algebraic-cf",flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-started:.6f}",file=sys.stderr,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("seed",type=int)
    parser.add_argument("trials",type=int)
    parser.add_argument("quality",type=float)
    args=parser.parse_args()
    run(args.seed,args.trials,args.quality)
