import os
import subprocess
from refine import pool
from runner import ROOT, RUN, add, connection, prefix, prime_powers, trial_primes

def main():
    db=connection()
    size=pool("mixed.bin",4*10**20,10**26,337,337)
    for n in (2,3,4,5,7):
        for i in range(0,size,4000):
            add(db,f"mixed-{n}-{i:07}",prefix("mixed","mixed.bin",1.33,503)+
                [i,min(size,i+4000),n,320 if n<5 else 512,2])
    db.commit()
    pool("fold-input.bin",5*10**7,10**15,860,673)
    ratios=RUN/"pools"/"fold-neighbors.bin"
    if not ratios.exists():
        temporary=ratios.with_suffix(".tmp")
        subprocess.run([str(ROOT/"search"),"ratios",str(RUN/"pools"/"fold-input.bin"),
                        str(temporary),"15","400000"],check=True)
        os.replace(temporary,ratios)
    size=ratios.stat().st_size//24
    for i in range(0,size,400000):
        add(db,f"fold-real-{i:07}",prefix("fold",ratios.name,1.33,503)+[1,1,80,i,i+400000])
    for p in trial_primes(337):
        selection=list(prime_powers(p,200000,25000000))
        for mod in set(selection[:1]+selection[-1:]):
            add(db,f"fold-mod-{mod:011}",prefix("fold",ratios.name,1.33,503)+[mod,p,32,0,size])
    db.commit()

if __name__=="__main__":
    main()
