import math
import struct
from refine import pool
from runner import RUN, add, connection, prefix, prime_powers, trial_primes

def main():
    db=connection()
    n=pool("band.bin", 4*10**20, 10**22, 30000, 1823)
    ps=trial_primes(641)
    for p in ps:
        mods=list(prime_powers(p, 4*10**6, 2*10**9))
        if mods:
            for m in (mods[0],mods[-1]) if mods[0]!=mods[-1] else mods:
                add(db,f"band-dual-{m:015}",prefix("dual","band.bin",1.34,701)+[m,p,12])
    db.commit()
    for i,p in enumerate(ps[:12]):
        for q in ps[i+1:27]:
            pp=list(prime_powers(p,128,50000000))
            qq=list(prime_powers(q,128,50000000))
            viable=((m*k,m,k) for m in pp for k in qq if 8*10**6 <= m*k <= 3*10**9)
            picked=sorted(viable,key=lambda t:abs(math.log(t[1]/t[2]))+.2*abs(math.log10(t[0])-8))[:2]
            for m,_,_ in picked:
                add(db,f"band-compound-{m:015}",prefix("dual","band.bin",1.34,701)+[m,p*q,24])
    db.commit()
    pool("cf.bin",10**15,10**23,503,503)
    for i in range(48):
        add(db,f"cf-1-{i:03}",prefix("cf","cf.bin",1.3,157)+[761923+1717*i,250000,1000000])
    n=pool("sunit.bin",1,10**24,2310,31)
    counts={}
    with (RUN/"pools"/"sunit.bin").open("rb") as f:
        while block:=f.read(2000000):
            for record in struct.iter_unpack("<QQI",block):
                r=record[-1]
                if r<=31:
                    counts[r]=counts.get(r,0)+1
    for i in range(0,sum(counts.values()),16):
        add(db,f"sunit31-{i:05}",prefix("sunit","sunit.bin",1.28,41)+[i,i+16,31])
    db.commit()

if __name__ == "__main__":
    main()
