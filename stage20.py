"""Fold different small powers of ratios drawn from two independent censuses."""
import gzip
import math
import os
from pathlib import Path
import struct
from sympy import factorint
from runner import RUN,add,connection,prefix,prime_powers,trial_primes

FLOOR_RAD=1
RAD_LIMIT=4000000
RECORD=struct.Struct("<QQII")
SMALL=trial_primes(347)

def small_rad(n):
    r=1
    for p in SMALL:
        if p*p>n:
            break
        if n%p==0:
            r*=p
            while n%p==0:
                n//=p
    if n>1:
        root=math.isqrt(n)
        if root*root==n:
            n=small_rad(root)
        r*=n
    return r

def add_ratio(pool,n,d,r,s):
    if not n or not d or n==d or r*s>RAD_LIMIT:
        return
    if n<d:
        n,d,r,s=d,n,s,r
    for e in range(1,5):
        u,v=n**e,d**e
        if u>=2**64:
            break
        if u>=10**8:
            pool.setdefault((u,v),(r,s))

def main():
    ratios={}
    sunit=RUN/"pools"/"sunit-census.bin"
    for c,a in struct.iter_unpack("<QQ",sunit.read_bytes()):
        if c<2000 or c>10**13:
            continue
        b=c-a
        ra,rb,rc=small_rad(a),small_rad(b),small_rad(c)
        if ra*rb*rc>=c**.94:
            continue
        for n,d,r,s in ((c,b,rc,rb),(c,a,rc,ra),(b,a,rb,ra)):
            add_ratio(ratios,n,d,r,s)
    with gzip.open("sources/small_triples.gz","rt") as source:
        for line in source:
            c,a=map(int,line.split())
            if c<10000:
                continue
            if c>10**13:
                break
            b=c-a
            rb,rc=small_rad(b),small_rad(c)
            if rb*rc>RAD_LIMIT:
                continue
            add_ratio(ratios,c,b,rc,rb)
            ra=small_rad(a)
            if ra*rb*rc<c**.93:
                add_ratio(ratios,c,a,rc,ra)
                add_ratio(ratios,b,a,rb,ra)
    for tag in (11,15,19):
        path=RUN/"pools"/f"fold-wide-{tag}.bin"
        for n,d,r,s in RECORD.iter_unpack(path.read_bytes()):
            add_ratio(ratios,n,d,r,s)
    name="fold-census-and-powers.bin"
    path=RUN/"pools"/name
    temporary=path.with_suffix(".tmp")
    with temporary.open("wb") as f:
        for (n,d),(r,s) in ratios.items():
            f.write(RECORD.pack(n,d,r,s))
    os.replace(temporary,path)
    n=len(ratios)
    db=connection()
    for i in range(0,n,600000):
        add(db,f"foldmix-real-{i:08}",prefix("fold",name,1.34,1301)+[1,1,144,i,min(n,i+600000)])
    for p in trial_primes(701):
        available=list(prime_powers(p,1400000,900000000))
        for m in set(available[:2]+available[-1:]):
            add(db,f"foldmix-mod-{m:013}",prefix("fold",name,1.34,1301)+[m,p,64,0,n])
    db.commit()
    print(f"queued mixed-power folds from {n} ratios")

if __name__=="__main__":
    main()
