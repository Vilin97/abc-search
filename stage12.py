import gzip
import os
import struct
from runner import RUN, add, connection, prefix

def main():
    path=RUN/"pools"/"belyi-seeds.bin"
    if not path.exists():
        temporary=path.with_suffix(".tmp")
        with gzip.open("sources/small_triples.gz","rb") as source, temporary.open("wb") as out:
            for line in source:
                c,a=map(int,line.split())
                if c>3*10**12:
                    break
                if c>=31:
                    out.write(struct.pack("<QQ",c,a))
        os.replace(temporary,path)
    count=path.stat().st_size//16
    db=connection()
    for degree in range(3,10):
        for i in range(0,count,10000):
            add(db,f"belyi-{degree}-{i:08}",prefix("belyi",path.name,1.31,503)+[i,min(count,i+10000),degree])
    add(db,"lambda-seeds",prefix("lambda",path.name,1.25,389)+[0,60000])
    db.commit()

if __name__=="__main__":
    main()
