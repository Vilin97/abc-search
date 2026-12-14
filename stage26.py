"""Checkpoint linear congruences with two factored large terms and a bounded gap."""
from hashlib import blake2s
import json
from math import gcd,log10,prod
import random

from runner import FLOOR,add,connection,prefix,trial_primes
from stage23 import combined_moduli,power_anchors

RADICALS="coeff-radical.bin"
PRIMES=trial_primes(571)

def add_cell(db,name,a,ar,b,br,modulus,modulus_rad,maximum,gap,cap,mode):
    left,right=sorted(((a,ar),(b,br)))
    quality=1.49999999 if mode=="anchor-gap-exact" else 1.33
    add(db,name,prefix(mode,RADICALS,quality,1301)+
        [*left,*right,modulus,modulus_rad,maximum,gap,cap])

def add_targeted(db,rng):
    cells=set()
    for row in db.execute("""SELECT a,c,a_factors,b_factors,c_factors FROM audit
        WHERE CAST(quality AS REAL)>=1.37 ORDER BY CAST(quality AS REAL) DESC LIMIT 90"""):
        a,c,fa,fb,fc=row
        a,c=int(a),int(c)
        if a*8>=c:
            continue
        small,left,right=map(json.loads,(fa,fb,fc))
        moduli=combined_moduli(small)
        shapes=[]
        for side in (left,right):
            repeat=[(p,e) for p,e in side if e>1]
            exact=(prod(p**e for p,e in repeat),prod(p for p,e in repeat))
            shapes.append(sorted(set([exact,*power_anchors(side)])))
        if not moduli or not all(shapes):
            continue
        maximum=max(2*FLOOR,min(3*c,10**35))
        gap=min(maximum//8,max(3*a,maximum//10**8))
        cap=250000000
        for i in range(48):
            x,xr=rng.choice(shapes[0])
            y,yr=rng.choice(shapes[1])
            m,mr=rng.choice(moduli)
            if min(x,y)<2 or max(x,y)>maximum or max(xr,yr)>=2**32:
                continue
            if gcd(xr,yr)!=1 or gcd(xr*yr,mr)!=1 or gap<m:
                continue
            ycap=min(cap,maximum//max(x,y))
            if (gap//m)*ycap>35000*min(x,y):
                continue
            if i%3==0:
                gap_to_search=gap
            else:
                gap_to_search=max(m,gap//(3 if i%3==1 else 12))
            cells.add((x,xr,y,yr,m,mr,maximum,gap_to_search,cap))
    for args in sorted(cells):
        key=blake2s(str(args).encode(),digest_size=9).hexdigest()
        add_cell(db,f"anchor-gap-target-{key}",*args,"anchor-gap-factor")
    return len(cells)

def add_random(db,rng,requested,name,exact=False):
    count=0
    for attempt in range(8*requested):
        p,q,r,s,t,w=rng.sample(PRIMES[:rng.choice((12,23,40,70))],6)
        height=rng.choice((22,22,23,24,25,27,29,31,33))
        maximum=10**height
        divisors=(48,160,512,2048,8192) if exact else (96,300,1024,4096,16384,131072,1048576)
        divisor=rng.choice(divisors)
        gap=maximum//divisor
        capacities=(1750000,4500000,7000000,10000000) if exact else (10000000,50000000,250000000,1000000000)
        cap=rng.choice(capacities)
        options=[]
        for primary,secondary in ((p,q),(r,s)):
            digits=height-rng.uniform(5,9)
            extra=rng.randint(2,8) if rng.randrange(3) else 0
            exponent=max(2,round((digits-extra*log10(secondary))/log10(primary)))
            options.append((primary**exponent*secondary**extra,primary*(secondary if extra else 1)))
        (x,xr),(y,yr)=sorted(options)
        if y>maximum:
            continue
        ycap=min(cap,maximum//y)
        candidate_area=gap*ycap//x
        densities=(32768,131072,524288,2097152,8388608) if exact else (64,256,768,2048,8192)
        desired=rng.choice(densities)
        digits=log10(max(2,candidate_area//desired))
        secondary=rng.uniform(.25,.65) if attempt%3 else 0
        other_exponent=max(2,round(digits*secondary/log10(w))) if secondary else 0
        exponent=max(2,round((digits-other_exponent*log10(w))/log10(t)))
        modulus=t**exponent*w**other_exponent
        lower,upper=(18000,18000000) if exact else (4,35000)
        if not 3<=modulus<2**64 or not lower<=candidate_area//modulus<=upper:
            continue
        mode="anchor-gap-exact" if exact else ("anchor-gap-factor" if attempt%5==0 else "anchor-gap")
        add_cell(db,f"{name}-{count:04}",x,xr,y,yr,modulus,t*(w if other_exponent else 1),
                 maximum,gap,cap,mode)
        count+=1
        if count==requested:
            break
    return count

if __name__=="__main__":
    rng=random.Random(901876437331)
    with connection() as db:
        print("Anchored gap targets",add_targeted(db,rng))
        print("Random anchored gap cells",add_random(db,rng,420,"anchor-gap-pilot"))
