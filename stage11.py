"""Dense near-threshold modular-line grid, followed by composite-power samples."""
from itertools import combinations
import math
import random
from refine import binary_index
from runner import RUN, add, connection, prefix, prime_powers, trial_primes

COEFF=RUN/"pools"/"coeff-radical.bin"

def enqueue(db,key,name,anchor,radical,modulus,mod_radical):
    file=RUN/"pools"/name
    count=file.stat().st_size//20
    begin=binary_index(file,max(anchor,1))
    if begin<count:
        add(db,key,prefix("line",name,1.36,1301)+
            [COEFF,anchor,radical,modulus,mod_radical,10000000,begin,count])

def main():
    db=connection()
    rng=random.Random(1495386231)
    primes=trial_primes(199)
    for q in primes[:18]:
        moduli=list(prime_powers(q,8000000,2400000000))
        selected=sorted(set(moduli[:2]+moduli[-1:]))
        for p in primes[:20]:
            if p==q:
                continue
            for value in prime_powers(p,2*10**10,10**21):
                for m in selected:
                    enqueue(db,f"line-grid-{p}-{value}-{m}","line21.bin",value,p,m,q)
        db.commit()
    for i in range(11000):
        p,r,q,t=rng.sample(primes[:rng.choice((12,19,26))],4)
        band=rng.choices((21,23,25,27),(7,3,2,1),k=1)[0]
        target=rng.triangular(band-14,band,band-5)
        scale=rng.uniform(.12,.60)
        e=max(3,round(target*(1-scale)/math.log10(p)))
        f=max(2,round(target*scale/math.log10(r)))
        anchor=p**e
        radical=p
        if i%4!=0:
            anchor*=r**f
            radical*=r
        msize=rng.triangular(7,14,9)
        split=rng.uniform(.14,.55)
        mpower=max(2,round(msize*(1-split)/math.log10(q)))
        tpower=max(2,round(msize*split/math.log10(t)))
        modulus=q**mpower
        mod_radical=q
        if i%3!=0:
            modulus*=t**tpower
            mod_radical*=t
        while modulus<4_000_000:
            modulus*=q
        if modulus<2**64:
            enqueue(db,f"line-mixed-{i:06}",f"line{band}.bin",anchor,radical,modulus,mod_radical)
        if i%100==0:
            db.commit()
    db.commit()

if __name__=="__main__":
    main()
