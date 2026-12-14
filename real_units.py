"""LLL searches for unusually close pairs of S-units in the real embedding."""
import argparse
from itertools import combinations
from math import log,log2
import random
import sys
import time
from fpylll import IntegerMatrix,LLL
from gmpy2 import context,get_context,iroot,is_power,log as numeric_log,remove
from runner import FLOOR,trial_primes

PRIMES=trial_primes(1201)
TRIAL=PRIMES
LOGS={p:log2(p) for p in PRIMES}

def score(a,b,known_rad,threshold):
    c=max(a,b)
    difference=abs(a-b)
    if not difference or c<=FLOOR:
        return
    target=log(c)/threshold
    if log(known_rad)>target:
        return
    n=difference
    rad=known_rad
    for p in TRIAL:
        if n%p==0:
            n,_=remove(n,p)
            rad*=p
            if log(rad)>target:
                return
    if log(int(n*rad))>target and n>1 and is_power(n):
        for e in TRIAL:
            if e>=n.bit_length():
                break
            root,exact=iroot(n,e)
            if exact:
                n=root
                if log(int(n*rad))<=target:
                    break
    rad=int(n*rad)
    q=log(c)/log(rad)
    if q>=threshold:
        a=min(min(a,b),difference)
        return a,c-a,c,rad,q

def coefficients(matrix,weights,rng,style):
    d=len(weights)
    rows=[tuple(int(matrix[i,j])//weights[j] for j in range(d)) for i in range(d)]
    yield from rows
    for a,b in combinations(rows,2):
        yield tuple(x+y for x,y in zip(a,b))
        yield tuple(x-y for x,y in zip(a,b))
        if style:
            yield tuple(2*x+y for x,y in zip(a,b))
            yield tuple(x-2*y for x,y in zip(a,b))
    for _ in range(style*12):
        n=rng.choices((-2,-1,0,1,2),weights=(1,3,8,3,1),k=d)
        yield tuple(sum(x*m for x,m in zip(column,n)) for column in zip(*rows))

def run(seed,trials,style,threshold):
    rng=random.Random(seed)
    weights=[1/p**.75 for p in PRIMES]
    with context(get_context(),precision=240):
        logs={p:numeric_log(p) for p in PRIMES}
    precision=1<<70
    began=time.monotonic()
    tested=reported=0
    for _ in range(trials):
        n=rng.randint(4,12)
        support=set()
        while len(support)<n:
            support.add(rng.choices(PRIMES,weights)[0])
        support=tuple(sorted(support))
        k=10**rng.randint(max(3,n-3),n+12)
        matrix=IntegerMatrix(n,n+1)
        with context(get_context(),precision=240):
            real_weights=[int(round(precision*logs[p])) for p in support]
            for i,p in enumerate(support):
                matrix[i,i]=real_weights[i]
                matrix[i,n]=int(round(precision*k*logs[p]))
        LLL.reduction(matrix)
        for vector in coefficients(matrix,real_weights,rng,style):
            bits=max(sum(abs(e)*LOGS[p] for e,p in zip(vector,support) if e>0),
                     sum(abs(e)*LOGS[p] for e,p in zip(vector,support) if e<0))
            if not 67<bits<180:
                continue
            a=b=rad=1
            for e,p in zip(vector,support):
                if e:
                    rad*=p
                    if e>0:
                        a*=p**e
                    else:
                        b*=p**(-e)
            tested+=1
            candidate=score(a,b,rad,threshold)
            if candidate:
                print(*candidate,"real-unit",flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-began:.6f}",file=sys.stderr,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("seed",type=int)
    parser.add_argument("trials",type=int)
    parser.add_argument("style",type=int)
    parser.add_argument("threshold",type=float)
    args=parser.parse_args()
    run(args.seed,args.trials,args.style,args.threshold)
