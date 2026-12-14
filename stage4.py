from refine import near, pool
from runner import RUN, add, connection, prefix, prime_powers, trial_primes

def p_adic(db):
    strong_primes=trial_primes(227)
    for n in (3,4,5,2,6,7,8,9,10,11,12):
        cap=768 if n in (2,3,4,5) else 512
        for p in strong_primes:
            step=32 if n in (3,4,5) and p<=37 else 64
            lo_mod=int(10**max(3,40/n-2))
            hi_mod=int(10**min(19,67/n+1))
            for lo in range(1,cap+1,step):
                add(db,f"padic4-{n:02}-{p:03}-{lo:04}",
                    prefix("padic","none",1.36,997)+[lo,lo+step,cap,p,n,3,lo_mod,hi_mod])
    db.commit()

def wide(db):
    names=[]
    for low in (21,23,25,27,29):
        minimum=4*10**20 if low==21 else 10**low
        name=f"wide{low}.bin"
        n=pool(name,minimum,10**(low+2),6000,3581)
        near(db,name,0,n,96)
        names.append(name)
        db.commit()
    for p in trial_primes(1193):
        options=list(prime_powers(p,2*10**6,10**10))
        if not options:
            continue
        for name in names:
            for m in sorted(set((options[0],options[len(options)//2],options[-1]))):
                add(db,f"{name}-mod4-{m:018}",prefix("dual",name,1.36,997)+[m,p,36])
    db.commit()

def main():
    db=connection()
    p_adic(db)
    for i in range(448):
        add(db,f"mult-wide-{i:04}",["mult",30141761+91747*i,3000,i%3,1.34])
    db.commit()
    wide(db)

if __name__=="__main__":
    main()
