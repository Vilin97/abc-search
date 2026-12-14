from itertools import combinations
import math
import os
import random
import subprocess
from refine import pool, binary_index
from runner import ROOT,RUN,add,connection,prefix,prime_powers,trial_primes

def table():
    path=RUN/"pools"/"coeff-radical.bin"
    if not path.exists():
        temporary=path.with_suffix(".tmp")
        subprocess.run([str(ROOT/"search"),"radtable",str(temporary),"10000000"],check=True)
        os.replace(temporary,path)
    return path

def main():
    db=connection()
    coeff=table()
    rng=random.Random(59193142019)
    for band,lo in ((21,6*10**20),(23,10**23),(25,10**25),(27,10**27)):
        name=f"line{band}.bin"
        size=pool(name,lo,10**(band+2),2800,883)
        queue=[]
        anchors=[]
        for p in trial_primes(389):
            for value in prime_powers(p,10**(band-14),10**(band+1)):
                if value//p>=100000:
                    anchors.append((value,p))
        options=[]
        for q in trial_primes(443):
            options.extend((m,q) for m in prime_powers(q,4*10**6,7*10**10))
        for i in range(2300):
            anchor,p=rng.choice(anchors)
            mod,q=rng.choice(options)
            if p==q:
                continue
            start=binary_index(RUN/"pools"/name,max(lo,anchor))
            if start==size:
                continue
            queue.append((i,anchor,p,mod,q,start))
        if band==25:
            queue.append((99999,5**22,5,2**23,2,0))
        for i,anchor,p,mod,q,start in queue:
            add(db,f"line-{band}-{i:05}",prefix("line",name,1.35,997)+
                [coeff,anchor,p,mod,q,10_000_000,start,size])
        db.commit()

if __name__=="__main__":
    main()
