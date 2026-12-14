"""Use large repeated-prime patterns in strong triples to choose new collisions."""
from itertools import permutations
import json
from math import gcd,log10,prod
from pathlib import Path
import random
from sympy import factorint,nextprime,prevprime
from runner import RUN,add,connection,prefix

def inputs():
    result={}
    for line in Path("sources/high-quality.txt").read_text().splitlines()[:50]:
        terms=tuple(map(int,line.split()))
        if terms[-1]>10**19:
            result[terms]=[
                [(int(p),int(e)) for p,e in factorint(n).items()] for n in terms
            ]
    exact=RUN/"verified-candidates.json"
    if exact.exists():
        for candidate in json.loads(exact.read_text()):
            result[tuple(candidate["triple"])]=candidate["factorizations"]
    return result

def schedule():
    db=connection()
    rng=random.Random(438931381)
    seen=set()
    radical_table=RUN/"pools"/"coeff-radical.bin"
    for terms,facts in inputs().items():
        for first,second,third in permutations(range(3),3):
            if terms[second]<10**16:
                continue
            band=min((20,24,27),key=lambda b:abs(log10(terms[second])-b))
            pool=f"rootcol-known-{band}.bin"
            for degree in (2,3,4,5,6):
                coefficient=prod(p**(e%degree) for p,e in facts[first])
                coefficient_rad=prod(p for p,e in facts[first] if e%degree)
                base=prod(p**(e//degree) for p,e in facts[first])
                if not 100<=base<=1300000 or coefficient>10**21 or coefficient_rad>100000:
                    continue
                for p,e in facts[third]:
                    if e<3 or gcd(p,coefficient_rad)!=1:
                        continue
                    for drop in (0,1,2):
                        if e-drop<2:
                            continue
                        modulus=p**(e-drop)
                        if not 10**6<=modulus<2**63:
                            continue
                        choices=[(coefficient,coefficient_rad)]
                        for prime,exponent in facts[first]:
                            if exponent%degree and rng.randrange(4)==0:
                                for neighbor in (int(prevprime(prime)) if prime>2 else 3,int(nextprime(prime))):
                                    candidate=coefficient//prime**(exponent%degree)*neighbor**(exponent%degree)
                                    radical=prod(int(q) for q in factorint(candidate))
                                    if radical<2**32:
                                        choices.append((candidate,radical))
                        for value,rad in choices:
                            key=(pool,value,modulus,degree)
                            if key in seen or gcd(value,modulus)!=1:
                                continue
                            seen.add(key)
                            add(db,f"rootstruct-{pool}-{value}-{modulus}-{degree}",prefix("rootcol-factor",pool,1.35,1103)+
                                [radical_table,value,rad,modulus,p,degree,min(1800000,max(180000,base*4))])
    db.commit()
    print(f"queued {len(seen)} structured root collision cells")

if __name__=="__main__":
    schedule()
