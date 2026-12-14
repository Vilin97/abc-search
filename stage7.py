import os
import subprocess
from pathlib import Path
from refine import pool
from runner import ROOT, RUN, add, connection, prefix, prime_powers, trial_primes

def ratios(name,args):
    path=RUN/"pools"/name
    if not path.exists():
        temporary=path.with_suffix(".tmp")
        command=args[:2]+[str(temporary)]+args[2:]
        subprocess.run([str(ROOT/"search"),*map(str,command)],check=True)
        os.replace(temporary,path)
    return path.stat().st_size//24

def plan(db,name,size,prime_max,minmod):
    if not size:
        return
    for i in range(0,size,550000):
        add(db,f"{name}-real-{i:08}",prefix("fold",name,1.34,1009)+[1,1,96,i,min(size,i+550000)])
    for p in trial_primes(prime_max):
        available=list(prime_powers(p,minmod,2*10**8))
        for mod in set(available[:1]+available[-1:]):
            add(db,f"{name}-mod-{mod:013}",prefix("fold",name,1.34,1009)+[mod,p,40,0,size])
    db.commit()

def main():
    db=connection()
    for tag,lo,hi,cap,window in (("11",10**9,10**13,2200,12),
                                ("15",10**11,10**16,2600,20),
                                ("19",10**13,10**19,1400,15)):
        input_name=f"fold-in-{tag}.bin"
        pool(input_name,lo,hi,cap,cap)
        name=f"fold-wide-{tag}.bin"
        size=ratios(name,["ratios",RUN/"pools"/input_name,window,4000000])
        plan(db,name,size,419,900000)
    name="fold-catalog.bin"
    size=ratios(name,["catratios",RUN/"pools"/"lift-small_triples.bin",10**10,10**17,8000000,401])
    plan(db,name,size,607,600000)

if __name__=="__main__":
    main()
