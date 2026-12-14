import math
import random
from runner import add,connection,prefix,trial_primes

def main():
    db=connection()
    rng=random.Random(1713985764)
    for i in range(6900):
        n=rng.choice((2,3,3,3,4,4,5,5,6,7,8,9))
        pcap=rng.choice((47,151,401,967,1613))
        p=rng.choice(trial_primes(pcap))
        cap=rng.choice((600,847,1023,1600,2048,2740,3700))
        minimum=max(1,cap//4) if cap>847 and i%3 else 1
        lo=rng.randint(minimum,cap)
        hi=min(lo+24,cap+1)
        mod_lo=int(10**max(3,40/n-2))
        mod_hi=int(10**min(19,75/n+1))
        add(db,f"padic5-{i:05}",prefix("padic","none",1.35,1601)+
            [lo,hi,cap,p,n,rng.choice((1,2,3)),mod_lo,mod_hi])
        if i%250==0:
            db.commit()
    db.commit()

if __name__=="__main__":
    main()
