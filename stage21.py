"""Search exact S-unit equations over prime sets seen in strong triples."""
from itertools import chain
import json
from math import prod
from pathlib import Path
from sympy import factorint,nextprime,prevprime
from runner import FLOOR,RUN,add,connection

def schedule():
    records=[]
    catalog=Path("sources/high-quality.txt").read_text().splitlines()
    for line in catalog[:60]:
        a,b,c=map(int,line.split())
        if c<10**17:
            continue
        primes=tuple(sorted(set(chain.from_iterable(factorint(n) for n in (a,b,c)))))
        records.append((c,tuple(map(int,primes))))
    for x in json.loads((RUN/"verified-candidates.json").read_text()):
        primes=tuple(sorted(set(p for a in x["factorizations"] for p,_ in a)))
        records.append((x["triple"][2],primes))
    sets={}
    for c,primes in records:
        if 5<=len(primes)<=10 and 53<primes[-1]<2**32:
            ceiling=max(10**23,min(c*24,10**28))
            sets[primes]=max(ceiling,sets.get(primes,0))
            if len(primes)<=8:
                for index in range(max(1,len(primes)-2),len(primes)):
                    p=primes[index]
                    for q in (int(nextprime(p)),int(prevprime(p))):
                        changed=tuple(sorted(set(primes[:index]+(q,)+primes[index+1:])))
                        sets[changed]=max(ceiling,sets.get(changed,0))
    db=connection()
    for primes,hi in sets.items():
        q=len(primes)
        width=270 if q>=9 else 600
        for first in range(0,3**q,width):
            tag="-".join(map(str,primes))
            add(db,f"fixed-support-{tag}-{first:06}",["fixed-support","none",FLOOR,1.49999999,7,
                hi,first,min(first+width,3**q),*primes])
        db.commit()
    print("exact prime sets",len(sets))

if __name__=="__main__":
    schedule()
