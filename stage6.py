from itertools import combinations
import math
import random
from runner import add, connection, prefix

def main():
    rng=random.Random(730194263)
    db=connection()
    for n in (3,4,5,6,7,8,9,2,11):
        cap=512 if n in (3,4,5) else 384
        for p,q in combinations([2,3,5,7,11,13,17,19,23,29,31],2):
            for size in (23,27,31):
                logm=2*size/n
                left=logm*rng.uniform(.32,.67)
                pm=p**max(2,round(left/math.log10(p)))
                qm=q**max(2,round((logm-left)/math.log10(q)))
                if pm*qm>=2**64:
                    continue
                for lo in range(1,cap+1,64):
                    add(db, f"crt{n:02}-{p:02}-{q:02}-{size:02}-{lo:04}",
                        prefix("crt","none",1.34,997)+
                        [lo,lo+64,cap,p,q,n,pm,qm,2,rng.choice((0,4,16))])
        db.commit()

if __name__=="__main__":
    main()
