"""Durable, ordered enumeration of the two smallest radical ranges."""
from itertools import combinations,zip_longest
import json
from math import factorial,gcd,isqrt,log,prod
from pathlib import Path
import random
from runner import FLOOR,RUN,WINNER,add,connection
import time

def cbrt(n):
    lo,hi=0,1<<((n.bit_length()+2)//3)
    while lo<hi:
        mid=(lo+hi+1)//2
        if mid**3<=n:
            lo=mid
        else:
            hi=mid-1
    return lo

def squarefree(r):
    p=2
    while p*p<=r:
        if r%p==0:
            r//=p
            if r%p==0:
                return False
        p+=1
    return True

def add_band(db,lo,hi,rx,width):
    if not FLOOR<=lo<hi or rx<1 or not squarefree(rx) or width<1:
        raise ValueError("invalid focused radical range")
    end=isqrt(cbrt(hi*hi-1)//rx)+1
    kind="exact-unit" if rx==1 else "exact-focus"
    for ry in range(rx,end,width):
        name=f"{kind}-{lo}-{hi}-{rx}-{ry}"
        add(db,name,["exact-rect","none",lo,1.49999999,7,hi,rx,ry,min(ry+width,end)],kind=kind)
    db.commit()

def add_gap_band(db,low,high,maximum,defect,relative_divisor,width,minimum=FLOOR):
    from refine import binary_index

    if not FLOOR<=minimum<maximum or not 0<defect<2**64 or relative_divisor<1 or width<1:
        raise ValueError("invalid exact gap band")
    low_path,high_path=RUN/"pools"/low,RUN/"pools"/high
    if not low_path.is_file() or not high_path.is_file():
        return 0
    first=binary_index(high_path,minimum+1)
    last=binary_index(high_path,maximum+1)
    count=0
    with high_path.open("rb") as source:
        for start in range(first,last,width):
            end=min(start+width,last)
            source.seek(20*(end-1))
            largest=int.from_bytes(source.read(16),"little")
            maximum_gap=max(1,largest//relative_divisor)
            name=f"exact-gap-{low}-{high}-{maximum}-{defect}-{relative_divisor}-{start}"
            if minimum>FLOOR:
                name+=f"-above-{minimum}"
            add(db,name,["exact-gap",low_path,minimum,1.49999999,1103,high_path,
                maximum,defect,maximum_gap,start,end])
            count+=1
    db.commit()
    return count

def add_wide_gap_bands(db):
    bands=[
        ("wide21","wide21",10**22,10**23,1024,8192),
        ("wide23","wide23",10**22,10**25,1024,8192),
        ("cross-power21","wide23",10**22,10**24,2048,8192),
        ("wide23","cross-power21",10**22,10**24,2048,8192),
        ("wide25","wide25",10**25,10**27,4096,8192),
        ("cross-power25","wide25",10**25,10**27,4096,8192),
        ("wide25","cross-power25",10**25,10**27,4096,8192),
        ("wide27","wide27",10**27,6*10**28,8192,6144),
    ]
    return sum(add_gap_band(db,low+".bin",high+".bin",upper,1<<62,ratio,width,lower)
               for low,high,lower,upper,ratio,width in bands)

def pair_frontiers(db):
    previous={}
    for row in db.execute("SELECT args FROM work WHERE kind='exact-pair' AND state<>'error'"):
        hi,r,s=map(int,json.loads(row[0])[5:])
        previous[r,s]=max(previous.get((r,s),FLOOR),hi)
    return previous

def add_pair_cell(db,left,right,hi,previous,radical_limit):
    r,s=sorted((prod(left),prod(right)))
    if s>=2**32 or r*s<100000 or gcd(r,s)!=1:
        return False
    if radical_limit:
        hi=min(hi,isqrt((r*s*(radical_limit+1))**3))
    lo=max(FLOOR,previous.get((r,s),FLOOR),isqrt((r*s)**3))
    if lo>=hi:
        return False
    estimate=prod(prod(log(hi)/log(p)+1 for p in side)/factorial(len(side)) for side in (left,right))
    if estimate>(3*10**8 if radical_limit else 8*10**7):
        return False
    add(db,f"exact-pair-{r}-{s}-{lo}-{hi}",["exact-pair","none",lo,1.49999999,7,hi,r,s])
    previous[r,s]=hi
    return True

def add_pairs(db,requested,radical_limit=None):
    from sympy import nextprime,prevprime

    if not db.execute("SELECT 1 FROM sqlite_master WHERE name='audit'").fetchone():
        return 0
    previous=pair_frontiers(db)
    families=[]
    for row in db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
            WHERE CAST(quality AS REAL)>=1.36 ORDER BY CAST(quality AS REAL) DESC LIMIT 55"""):
        c,*factors=row
        hi=min(10**28,max(10**23,3*int(c)))
        supports=[tuple(sorted(p for p,e in json.loads(side))) for side in factors]
        direct=[]
        variations=[]
        for left,right in combinations(supports,2):
            if max(len(left),len(right))>4:
                continue
            direct.append((left,right,hi))
            for with_peak,other in ((left,right),(right,left)):
                peak=with_peak[-1]
                if peak<7:
                    continue
                smaller=with_peak[:-1]
                before=after=peak
                for _ in range(4 if radical_limit else 1):
                    before=int(prevprime(before)) if before>2 else 0
                    after=int(nextprime(after))
                    for q in (before,after):
                        if q and q not in smaller and q not in other:
                            variations.append(((*smaller,q),other,hi))
                if len(smaller)>=2:
                    variations.append((smaller,other,hi))
        families.append(direct+variations)
    count=0
    for batch in zip_longest(*families):
        for item in batch:
            if item is None:
                continue
            left,right,hi=item
            count+=add_pair_cell(db,left,right,hi,previous,radical_limit)
            if count==requested:
                db.commit()
                return count
    db.commit()
    return count

def add_pair_neighborhood(db,epoch,requested):
    from sympy import nextprime

    if not db.execute("SELECT 1 FROM sqlite_master WHERE name='audit'").fetchone():
        return 0
    previous=pair_frontiers(db)
    seeds=[]
    for c,*factors in db.execute("""SELECT c,a_factors,b_factors,c_factors FROM audit
            WHERE CAST(quality AS REAL)>=1.37 ORDER BY CAST(quality AS REAL) DESC LIMIT 70"""):
        supports=[tuple(sorted(p for p,e in json.loads(side))) for side in factors]
        largest,second=sorted(supports,key=prod,reverse=True)[:2]
        if max(len(largest),len(second))<=4:
            seeds.append((largest,second,min(10**28,max(10**23,15*int(c)))))
    if not seeds:
        return 0
    rng=random.Random(96584793121+epoch*876859291)
    count=0
    for _ in range(24*requested):
        left,right,hi=rng.choice(seeds)
        if rng.randrange(2):
            left,right=right,left
        p=left[-1]
        q=int(nextprime(rng.randrange(max(2,p//3),3*p+1)))
        if q in left or q in right:
            continue
        left=(*left[:-1],q)
        if rng.randrange(3)==0:
            p=right[-1]
            q=int(nextprime(rng.randrange(max(2,p//3),3*p+1)))
            if q not in left and q not in right:
                right=(*right[:-1],q)
        count+=add_pair_cell(db,left,right,hi,previous,rng.choice((512,1024,2048,4096)))
        if count==requested:
            break
    db.commit()
    return count

def service():
    db=connection()
    db.execute("""CREATE TABLE IF NOT EXISTS exact_cursor (
                  id INTEGER PRIMARY KEY CHECK(id=1), low TEXT, high TEXT, rx INTEGER, ry INTEGER)""")
    db.execute("INSERT OR IGNORE INTO exact_cursor VALUES(1,?,?,1,1)",(str(FLOOR),str(650000000000000000000)))
    db.commit()
    while not WINNER.exists():
        pending=db.execute("""SELECT count(*) FROM work WHERE kind='exact-rect'
                               AND state IN ('pending','running')""").fetchone()[0]
        if pending<35:
            row=db.execute("SELECT * FROM exact_cursor WHERE id=1").fetchone()
            lo,hi,rx,ry=map(int,(row["low"],row["high"],row["rx"],row["ry"]))
            for _ in range(75-pending):
                threshold=cbrt(hi*hi-1)
                while not squarefree(rx) or rx*ry*ry>threshold:
                    rx+=1
                    ry=rx
                    if rx>cbrt(threshold):
                        lo=hi
                        hi=hi*5//4
                        rx=ry=1
                        threshold=cbrt(hi*hi-1)
                width=3072 if rx==1 else 256 if rx<=19 else 96
                end=min(ry+width,isqrt(threshold//rx)+1)
                name=f"exact-rect-{hi}-{rx}-{ry}"
                add(db,name,["exact-rect","none",lo,1.49999999,7,hi,rx,ry,end])
                ry=end
            db.execute("UPDATE exact_cursor SET low=?,high=?,rx=?,ry=? WHERE id=1",(str(lo),str(hi),rx,ry))
            db.commit()
        time.sleep(8)

if __name__=="__main__":
    service()
