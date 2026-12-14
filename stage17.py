import random
import struct
from refine import pool
from runner import RUN,add,connection,prefix,prime_powers,trial_primes

def main():
    db=connection()
    rng=random.Random(411939472663)
    for label,lo,hi in (("20",10**17,10**22),("24",10**21,10**25),("27",10**24,10**28)):
        name=f"rootcol-known-{label}.bin"
        coeff=f"rootcol-coeff-{label}.bin"
        pool(name,lo,hi,950,919)
        pool(coeff,10**(int(label)-15),10**(int(label)-4),530,523)
        raw=(RUN/"pools"/coeff).read_bytes()
        count=len(raw)//20
        primes=trial_primes(389)
        for i in range(1300):
            row=rng.randrange(count)
            low,high,rad=struct.unpack_from("<QQI",raw,row*20)
            coefficient=low+(high<<64)
            p=rng.choices(primes,weights=[q**-.5 for q in primes],k=1)[0]
            if rad%p==0:
                continue
            modulus=rng.choice(list(prime_powers(p,2*10**7,3*10**14)))
            degree=rng.choice((2,2,3,3,3,4,5))
            add(db,f"rootcollision-{label}-{i:05}",prefix("rootcol",name,1.34,907)+
                [RUN/"pools"/"coeff-radical.bin",coefficient,rad,modulus,p,degree,rng.choice((150000,300000,600000))])
        db.commit()

if __name__=="__main__":
    main()
