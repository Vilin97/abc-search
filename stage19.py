"""Search modular collisions between broad, exactly factored powered pools."""
import os
import struct
import subprocess
from runner import ROOT,RUN,add,connection,prefix,prime_powers,trial_primes
from refine import near

def powered(name,minimum,maximum,radmin,coefficients):
    path=RUN/"pools"/name
    if not path.exists():
        entries={}
        for coefficient in coefficients:
            tmp=path.with_suffix(".tmp")
            subprocess.run([str(ROOT/"search"),"powerpool",str(tmp),str(minimum),str(maximum),"20000000",
                            str(radmin),"3","14",str(coefficient)],check=True)
            for a,b,r in struct.iter_unpack("<QQI",tmp.read_bytes()):
                entries[b<<64|a]=r
        with tmp.open("wb") as out:
            for n,r in sorted(entries.items()):
                out.write(struct.pack("<QQI",n%(2**64),n//(2**64),r))
        os.replace(tmp,path)
    return path.stat().st_size//20

def main():
    db=connection()
    for label,lo,hi in (("21",5*10**18,10**23),("26",10**24,10**28)):
        name=f"powerpool-{label}.bin"
        size=powered(name,lo,hi,100000,[1,2,3,5,7,11,13,17,19])
        near(db,name,0,size,96)
        for p in trial_primes(617):
            values=list(prime_powers(p,5*10**6,10**12))
            for m in set(values[:1]+values[-1:]):
                add(db,f"powerpool-mod-{label}-{m:015}",prefix("dual-factor",name,1.35,1103)+[m,p,48])
        db.commit()

if __name__=="__main__":
    main()
