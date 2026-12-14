"""Build cross-collision pools of factored coefficients times powers."""
from bisect import bisect_left,bisect_right
import json
from math import gcd,prod
from pathlib import Path
import random
from struct import Struct

from gmpy2 import iroot
from sympy import factorint,nextprime,prevprime,primerange

from runner import FLOOR,RUN,connection

RECORD=Struct("<QQI")
RADICAL_LIMIT=120000000

def sources(db):
    result=[]
    control=next(line for line in Path("sources/high-quality.txt").read_text().splitlines()
                 if int(line.split()[2])==FLOOR)
    result.append([tuple((int(p),int(e)) for p,e in factorint(int(n)).items()) for n in control.split()])
    for row in db.execute("""SELECT a_factors,b_factors,c_factors FROM audit
        WHERE CAST(quality AS REAL)>=1.36 ORDER BY CAST(quality AS REAL) DESC LIMIT 65"""):
        result.append([json.loads(side) for side in row])
    return result

def inputs(db):
    roots={1:1}
    for name in ("small-smooth","small-tall","surd"):
        for lo,hi,rad in RECORD.iter_unpack((RUN/"pools"/f"{name}.bin").read_bytes()):
            value=(hi<<64)|lo
            if value<=10**15:
                roots[value]=rad
    for prime in map(int,primerange(2,250000)):
        roots[prime]=prime
    rng=random.Random(41021872569)
    coefficients={}
    nearby=set()
    for rank,record in enumerate(sources(db)):
        for side in record:
            for degree in (2,3,4,5,6):
                residue=[(p,e%degree) for p,e in side if e%degree]
                powers=[(p,e//degree) for p,e in side if e>=degree]
                value=prod(p**e for p,e in residue)
                radical=prod(p for p,e in residue)
                if value<=10**19 and radical<=RADICAL_LIMIT:
                    coefficients.setdefault((degree,value,radical),rank)
                root=prod(p**e for p,e in powers)
                root_rad=prod(p for p,e in powers)
                if 1<root<=10**15 and root_rad<=RADICAL_LIMIT:
                    roots[root]=root_rad
                    p,e=max(powers,key=lambda pair:pair[0])
                    for q in (int(nextprime(p)),int(prevprime(p)) if p>2 else 3):
                        changed=root//p**e*q**e
                        changed_rad=roots[root]//p
                        if changed_rad%q: changed_rad*=q
                        if 1<changed<=10**15 and changed_rad<=RADICAL_LIMIT:
                            roots[changed]=changed_rad
                if rank<16 and residue:
                    p,e=max(residue,key=lambda pair:pair[0])
                    q=int(nextprime(p))
                    changed=value//p**e*q**e
                    changed_rad=radical//p
                    if changed_rad%q: changed_rad*=q
                    if changed<=10**19 and changed_rad<=RADICAL_LIMIT:
                        nearby.add((degree,changed,changed_rad))
    frequent=list(coefficients)[:170]
    rest=list(coefficients)[170:]
    chosen=frequent+rng.sample(rest,min(60,len(rest)))
    neighbors=sorted(nearby-set(chosen))
    chosen.extend(rng.sample(neighbors,min(42,len(neighbors))))
    return roots,chosen

def build(name,lo,hi,roots,coefficients):
    path=RUN/"pools"/name
    if path.exists():
        return path.stat().st_size//RECORD.size
    values=sorted(roots)
    entries={}
    for degree,coefficient,radical in coefficients:
        least,exact=iroot((lo+coefficient-1)//coefficient,degree)
        most,_=iroot(hi//coefficient,degree)
        first=bisect_left(values,int(least)+int(not exact))
        last=bisect_right(values,int(most))
        for index in range(first,last):
            root=values[index]
            root_rad=roots[root]
            rad=radical*(root_rad//gcd(radical,root_rad))
            if rad<=RADICAL_LIMIT:
                entries.setdefault(coefficient*root**degree,rad)
    temporary=path.with_suffix(".tmp")
    with temporary.open("wb") as out:
        for value,radical in sorted(entries.items()):
            out.write(RECORD.pack(value%(2**64),value//2**64,radical))
    temporary.replace(path)
    return len(entries)

if __name__=="__main__":
    with connection() as db:
        roots,coefficients=inputs(db)
    print("Factored roots",len(roots),"coefficient-degree pairs",len(coefficients),flush=True)
    for name,lo,hi in (("cross-power21.bin",FLOOR//2,10**24),("cross-power25.bin",10**24,10**28)):
        print(name,build(name,lo,hi,roots,coefficients),flush=True)
