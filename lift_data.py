"""Index compressed ABC@home catalogues and schedule quadratic lifts."""
import gzip
import os
from pathlib import Path
import struct
import sys
from runner import RUN, add, connection, prefix

def load(source,name):
    path=RUN/"pools"/name
    if path.exists():
        return path.stat().st_size//16
    temporary=path.with_suffix(".tmp")
    count=0
    with gzip.open(source,"rb") as inp, temporary.open("wb") as output:
        pending=bytearray()
        for line in inp:
            c,a=map(int,line.split())
            if c<12_384_000_000:
                continue
            pending+=struct.pack("<QQ",c,a)
            count+=1
            if len(pending)>=2_000_000:
                output.write(pending)
                pending.clear()
        output.write(pending)
    os.replace(temporary,path)
    print(f"indexed {count} rows in {path}",flush=True)
    return count

def plan(source):
    name="lift-"+Path(source).name.replace(".gz",".bin")
    n=load(source,name)
    db=connection()
    for i in range(0,n,40000):
        add(db,f"{name}-{i:08}",prefix("lift",name,1.31,257)+[i,min(n,i+40000)])
    db.commit()

if __name__=="__main__":
    for source in sys.argv[1:]:
        plan(source)
