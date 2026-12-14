import math
import random
from runner import RUN, add, connection, prefix, prime_powers, trial_primes

def main():
    db=connection()
    ps=trial_primes(541)
    rng=random.Random(6211937314)
    radical_file=RUN/"pools"/"coeff-radical.bin"
    for band in (21,23,25,27):
        name=f"line{band}.bin"
        size=(RUN/"pools"/name).stat().st_size//20
        width=2
        for p in ps[:50]:
            options=list(prime_powers(p,10**(band-9),10**band))
            for divisor in options:
                add(db,f"round-{band}-{divisor}",prefix("round",name,1.35,1103)+
                    [radical_file,divisor,p,width,0,size])
        db.commit()
        for i in range(1600):
            p,q=rng.sample(ps[:rng.choice((14,26,42))],2)
            amount=rng.triangular(band-8,band,band-3)
            split=rng.uniform(.12,.5)
            m=p**max(2,round(amount*(1-split)/math.log10(p)))
            n=q**max(2,round(amount*split/math.log10(q)))
            add(db,f"round-cmp-{band}-{i:05}",prefix("round",name,1.35,1103)+
                [radical_file,m*n,p*q,rng.choice((1,1,2,3)),0,size])
        db.commit()

if __name__=="__main__":
    main()
