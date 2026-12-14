"""Schedule multiplicative and nearest-vector searches with a 2-adic constraint."""
import random

from runner import add,connection

def add_two_adic(db,rng,requested,name):
    for i in range(requested):
        seed=rng.getrandbits(64)
        if i%3==0:
            args=("evolve",seed,4800,1.33,"--two-adic")
            kind="evolve-two"
        else:
            style=rng.choice((1,1,2,3))
            bits=rng.choice((100,112,125,145,170,196))
            digits=rng.choice((10,13,17,21,24,27))
            prime_cap=rng.choice((149,251,433,733,997,1481))
            args=["mult",seed,3600,style,1.33,"--two-adic","--max-bits",bits,
                  "--mod-digits",digits,"--prime-cap",prime_cap]
            if i%2:
                args.append("--crt")
                kind="mult-two-crt"
            else:
                kind="mult-two"
        add(db,f"{name}-{i:04}",args,kind=kind)
    return requested

def add_affine(db,rng,requested,name):
    for i in range(requested):
        args=("evolve",rng.getrandbits(64),5600,1.33,"--two-adic","--affine")
        add(db,f"{name}-{i:04}",args,kind="evolve-affine")
    return requested

if __name__=="__main__":
    with connection() as db:
        print("2-adic lattice shards",add_two_adic(db,random.Random(914883156101),216,"two-adic-pilot"))
