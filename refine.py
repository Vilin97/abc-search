"""Add successive, durable parameter sweeps to the search queue."""
import math
import os
from pathlib import Path
import subprocess

from runner import ROOT, RUN, add, connection, prefix, prime_powers, trial_primes

def pool(name, lo, hi, cap, prime_cap, squareful=False):
    path = RUN/"pools"/name
    if not path.exists():
        temporary = path.with_suffix(".tmp")
        mode="gen-squareful" if squareful else "gen"
        subprocess.run([str(ROOT/"search"),mode,str(temporary),*map(str,[lo,hi,cap,prime_cap])],check=True)
        os.replace(temporary,path)
    return path.stat().st_size // 20

def near(db,name,start,count,window=32):
    for i in range(start,count,120000):
        add(db, f"{name}-near{window}-{i:09}",prefix("near",name,1.34,389)+[i,min(count,i+120000),window])

def prime_mods(db, name, prime_cap, mod_min, mod_max, quality=1.33):
    for p in trial_primes(prime_cap):
        for m in prime_powers(p, mod_min, mod_max):
            add(db,f"{name}-pure-{m:018}",prefix("mod",name,quality,503)+[m,p])

def binary_index(path, n):
    with path.open("rb") as file:
        lo, hi = 0, path.stat().st_size // 20
        while lo < hi:
            mid = (lo+hi)//2
            file.seek(20*mid)
            if int.from_bytes(file.read(16),"little") < n:
                lo = mid+1
            else:
                hi = mid
    return lo

def expand():
    db = connection()
    n = pool("mid.bin",10**19,10**23,3000,1500)
    prime_mods(db,"simple.bin",769,2*10**6,10**9)
    prime_mods(db,"mid.bin",397,5*10**7,10**11)
    near(db,"mid.bin",binary_index(RUN/"pools"/"mid.bin",613474845886230468750),n,96)
    db.commit()
    path = RUN/"pools"/"trial.bin"
    start = binary_index(path,613474845886230468751)
    count = binary_index(path,10**23)
    near(db,"trial.bin",start,count,48)
    db.commit()
    prime_mods(db,"mid.bin",997,10**8,10**11)
    near(db,"trial.bin",count,path.stat().st_size//20,32)
    db.commit()

if __name__ == "__main__":
    expand()
