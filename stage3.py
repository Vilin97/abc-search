from refine import pool
from runner import RUN, add, connection, prefix, trial_primes
import math

def main():
    db=connection()
    pool("lat-large.bin",10**13,10**23,301,293)
    for i in range(192):
        style=i%3
        add(db,f"lat3-{i:03}",prefix("lat","lat-large.bin",1.31,503)+[180623+59177*i,80000,2,style])
    db.commit()
    for n in range(2,13):
        for p in trial_primes(97):
            minimum=int(10**max(3,40/n-2))
            maximum=int(10**min(19,58/n+1))
            for lo in range(1,241,48):
                key=f"padic3-{n:02}-{p:02}-{lo:03}"
                add(db,key,prefix("padic","none",1.31,701)+[lo,lo+48,240,p,n,2,minimum,maximum])
    db.commit()
    path=RUN/"pools"/"band.bin"
    with path.open("rb") as file:
        data=file.read()
    import struct
    rows=sum(1 for _,_,r in struct.iter_unpack("<QQI",data) if r<=157)
    del data
    for i in range(0,rows,32):
        add(db,f"pair-band-{i:06}",prefix("pair","band.bin",1.37,389)+[i,i+32,157,3000])
    db.commit()

if __name__ == "__main__":
    main()
