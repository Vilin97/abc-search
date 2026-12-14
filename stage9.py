from refine import pool
from runner import RUN, add, connection, prefix, prime_powers, trial_primes

def schedule(db,low,high,pmin,pmax,mmin,mmax,tag):
    for p in trial_primes(pmax):
        if p<pmin:
            continue
        available=list(prime_powers(p,mmin,mmax))
        if available:
            for modulus in sorted(set(available[:1]+available[1:2]+available[-1:])):
                add(db, f"cross-{tag}-{modulus:018}",prefix("cross",low,1.35,1601)+
                    [RUN/"pools"/high,modulus,p])
    db.commit()

def main():
    db=connection()
    pool("cross-lo.bin",1,10**16,2800,1307)
    pool("cross-hi21.bin",4*10**20,10**22,95000,1823)
    schedule(db,"cross-lo.bin","cross-hi21.bin",2,1901,8*10**8,4*10**13,"21")
    pool("cross-mid.bin",10**10,10**21,1200,1069)
    pool("cross-hi25.bin",10**24,10**27,24000,2011)
    schedule(db,"cross-mid.bin","cross-hi25.bin",2,1601,6*10**9,5*10**15,"25")

if __name__=="__main__":
    main()
