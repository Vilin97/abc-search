"""Search local exponent and support changes around good primitive triples."""
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import struct
from sympy import factorint, nextprime, prevprime
from runner import RUN, add, connection, prefix

RAD_CAP=2**32-1
MAX_VALUE=10**33

@lru_cache(None)
def choices(p,e):
    result=[]
    for k in range(max(e-4,0),e+5):
        result.append((p**k,p if k else 1,abs(k-e),False))
    if p>=13 and e<=7:
        for q in (int(prevprime(p)),int(nextprime(p))):
            result.append((q**e,q,2,True))
            if e>=2:
                result.append((q**(e-1),q,3,True))
            result.append((q**(e+1),q,3,True))
    return result

def neighbors(value, factors, radius):
    out={}
    options=[choices(p,e) for p,e in sorted(factors.items())]
    lower=max(1,value//100000)
    upper=min(MAX_VALUE,value*100000)
    def visit(index,product,rad,cost,substitution):
        if rad>RAD_CAP or product>upper or cost>radius:
            return
        if index==len(options):
            if product>=lower:
                out[product]=rad
            return
        for multiplier,prime,delta,changed in options[index]:
            if changed and substitution:
                continue
            visit(index+1,product*multiplier,rad*prime if rad%prime else rad,cost+delta,substitution or changed)
    visit(0,1,1,0,False)
    return sorted(out.items())

def seeds():
    catalog=Path("sources/high-quality.txt")
    result=[tuple(map(int,line.split())) for line in catalog.read_text().splitlines()[:90]]
    local=RUN/"verified-candidates.json"
    if local.exists():
        result.extend(tuple(row["triple"]) for row in json.loads(local.read_text()))
    return list(dict.fromkeys(result))

def run(candidates=None, extra_radius=0):
    db=connection()
    for a,b,c in (seeds() if candidates is None else candidates):
        if c<10**14:
            continue
        pools=[]
        for i,value in enumerate((a,b,c)):
            radius=(5 if 10**19<=c<=10**27 else 4)+extra_radius
            tag=f"variant-{c}-{a}-{i}-{radius}.bin"
            path=RUN/"pools"/tag
            if not path.exists():
                factors={int(p):int(e) for p,e in factorint(value).items()}
                subset=neighbors(value,factors,radius)
                temporary=path.with_suffix(".tmp")
                with temporary.open("wb") as out:
                    for n,r in subset:
                        out.write(struct.pack("<QQI",n%(2**64),n//(2**64),r))
                temporary.replace(path)
            pools.append((tag,path.stat().st_size//20))
        for (left,left_n),(right,right_n) in combinations(pools,2):
            if not left_n or not right_n:
                continue
            if left_n>right_n:
                left,right=right,left
                left_n,right_n=right_n,left_n
            width=max(1,600000//right_n)
            for start in range(0,left_n,width):
                add(db,f"local-{left}-{right}-{start:05}",prefix("variants",left,1.36,1601)+
                    [RUN/"pools"/right,start,min(start+width,left_n)])
        db.commit()

if __name__=="__main__":
    run()
