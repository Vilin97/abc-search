"""Search short congruence lattices near exponent patterns of good triples."""
import argparse
from itertools import combinations
import json
from math import ceil,floor,log,log10,log2,prod
from pathlib import Path
import random
import sys
import time

from fpylll import CVP
from multiplicative import affine_projective_lattice,projective_lattice,reduced_lattice,score,trial_primes
from runner import catalogue_triples,connection

ROOT=Path(__file__).resolve().parent

def patterns():
    output=ROOT/"runs/patterns.json"
    if not output.exists():
        from sympy import factorint
        records=[tuple(map(int,l.split())) for l in (ROOT/"sources/high-quality.txt").read_text().splitlines()[:65]]
        exact=ROOT/"runs/verified-candidates.json"
        if exact.exists():
            records.extend(tuple(r["triple"]) for r in json.loads(exact.read_text()))
        rows=[]
        for a,b,c in set(records):
            factors=[{int(p):int(e) for p,e in factorint(n).items()} for n in (a,b,c)]
            for i,j in combinations(range(3),2):
                left,right=factors[i],factors[j]
                if not left or not right:
                    continue
                primes=sorted(left.keys()|right.keys())
                if not 3<=len(primes)<=12:
                    continue
                rows.append({"support":primes,"exponents":[left.get(p,0)-right.get(p,0) for p in primes],
                             "other_primes":list(factors[3-i-j]),"log_c":log10(max((a,b,c)[i],(a,b,c)[j]))})
        temporary=output.with_suffix(".tmp")
        temporary.write_text(json.dumps(rows))
        temporary.replace(output)
    return json.loads(output.read_text())

def two_adic_patterns():
    records=[]
    with connection() as db:
        rows=db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
            WHERE CAST(quality AS REAL)>=1.33 ORDER BY CAST(quality AS REAL) DESC LIMIT 240""").fetchall()
    for c,*factor_text in rows:
        sides=[dict(json.loads(text)) for text in factor_text]
        for i,j in combinations(range(3),2):
            left,right,other=sides[i],sides[j],sides[3-i-j]
            if 2 not in other:
                continue
            support=sorted(left.keys()|right.keys())
            if not 3<=len(support)<=12:
                continue
            records.append({"support":support,"exponents":[left.get(p,0)-right.get(p,0) for p in support],
                            "other_factors":other,"log_c":log10(int(c))})
    return records

def run(records,seed,count,quality,two_adic=False,affine=False):
    rng=random.Random(seed)
    ps=trial_primes(977)
    started=time.monotonic()
    tested=reported=0
    known=catalogue_triples()
    replacements=ps[1:] if two_adic else ps
    for _ in range(count):
        pattern=rng.choice(records)
        support=pattern["support"].copy()
        exponents=pattern["exponents"].copy()
        original_scale=pattern["log_c"]
        if rng.randrange(5):
            index=rng.randrange(len(support))
            pnew=rng.choice(replacements[:rng.choice((25,50,len(replacements)))])
            if pnew in support:
                continue
            support[index]=pnew
        if rng.randrange(5)==0:
            new=rng.choice(replacements[:45])
            if new not in support:
                support.append(new)
                exponents.append(0)
        if two_adic:
            factor=rng.triangular(20.7,30.5,21.15)/original_scale
            closeness=rng.choice((2,20,200,2000,20000,200000,2000000,20000000))
            other=pattern["other_factors"]
            k=max(5,round(other[2]*factor)+rng.randrange(-5,6)) if rng.randrange(3) else rng.randrange(20,66)
            powers=[(2,k)]
            choices=[(p,e) for p,e in other.items() if 3<=p<=977 and e>=2 and p not in support]
            if choices and rng.randrange(3):
                p,e=rng.choice(choices)
                powers.append((p,max(2,round(e*factor)+rng.randrange(-3,4))))
            forced=tuple(p for p,e in powers)
            modulus=prod(p**e for p,e in powers)
            result=None if affine else projective_lattice(powers,support,closeness)
        else:
            modulus_primes=[p for p in pattern["other_primes"] if 3<=p<=977 and p not in support]
            p=rng.choice(modulus_primes) if modulus_primes and rng.randrange(3) else rng.choice(ps[1:41])
            if p in support:
                continue
            k=rng.randint(ceil(log(10**6,p)),floor(log(10**16,p)))
            factor=rng.triangular(20.7,30.5,21.15)/original_scale
            closeness=rng.choice((2,20,200,2000,20000,200000,2000000,20000000))
            forced=(p,)
            modulus=p**k
            result=reduced_lattice(p,k,support,closeness)
        if not affine and result is None:
            continue
        target=[round(e*factor)+rng.choice((-2,-1,0,0,0,1,2)) for e in exponents]
        d=len(support)
        if affine:
            dominant=sorted(range(d),key=lambda i:abs(target[i])*log2(support[i]),reverse=True)[:3]
            indices=rng.sample(dominant,2 if d>=6 and rng.randrange(4)==0 else 1)
            fixed={i:target[i]+rng.choice((-1,0,0,0,1)) for i in indices}
            translated=affine_projective_lattice(powers,support,closeness,fixed)
            if translated is None:
                continue
            free,offset,basis,weights,real_target=translated
        else:
            basis,weights=result
            fixed={}
            free=list(range(d))
            offset=[0]*d
            real_target=0
        lattice_target=tuple(w*(target[i]-e) for i,w,e in zip(free,weights,offset))+(real_target,)
        closest=CVP.babai(basis,lattice_target)
        dimension=len(free)
        seed_vector=[int(closest[j])//weights[j]+offset[j] for j in range(dimension)]
        candidates=[seed_vector]
        for i in range(dimension):
            direction=[int(basis[i,j])//weights[j] for j in range(dimension)]
            candidates.append([x+y for x,y in zip(seed_vector,direction)])
            candidates.append([x-y for x,y in zip(seed_vector,direction)])
        for point in candidates:
            vector=[fixed.get(i,0) for i in range(d)]
            for i,value in zip(free,point):
                vector[i]=value
            bits=max(sum(abs(e)*log2(q) for e,q in zip(vector,support) if e>0),
                     sum(abs(e)*log2(q) for e,q in zip(vector,support) if e<0))
            if not 67<bits<121:
                continue
            left=right=rad=1
            for e,q in zip(vector,support):
                if e>0:
                    left*=q**e
                    rad*=q
                elif e<0:
                    right*=q**(-e)
                    rad*=q
            if (left-right)%modulus and (left+right)%modulus:
                continue
            tested+=1
            candidate=score(left,right,forced,modulus,rad,quality)
            if candidate and tuple(candidate[:3]) not in known:
                print(*candidate,"evolve-affine" if affine else ("evolve-two" if two_adic else "evolve"),flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-started:.6f}",file=sys.stderr,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("seed",type=int)
    parser.add_argument("trials",type=int)
    parser.add_argument("quality",type=float)
    parser.add_argument("--two-adic",action="store_true")
    parser.add_argument("--affine",action="store_true")
    args=parser.parse_args()
    if args.affine and not args.two_adic:
        parser.error("--affine requires --two-adic")
    run(two_adic_patterns() if args.two_adic else patterns(),args.seed,args.trials,args.quality,args.two_adic,args.affine)
