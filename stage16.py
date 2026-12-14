"""Pair small summands with factored large terms without a residue restriction."""
from refine import pool
from runner import RUN, add, connection, prefix

def main():
    db=connection()
    cases=(
        ("small-integers.bin",1,1,2048,2048,2048),
        ("small-smooth.bin",1,1,10**10,157,157),
        ("small-tall.bin",1,10**10,10**15,91,91),
    )
    sizes={}
    for name,_,lo,hi,rad,prime in cases:
        sizes[name]=pool(name,lo,hi,rad,prime)
    for low in (21,23,25):
        name=f"bright-{low}.bin"
        high=pool(name,613474845886230468751 if low==21 else 10**low,10**(low+2),503,503)
        for small,count in sizes.items():
            width=max(1,4000000//high)
            for start in range(0,count,width):
                if low>21 and start>=5000:
                    break
                add(db,f"small-pair-{low}-{small}-{start:06}",prefix("variants",small,1.36,997)+
                    [RUN/"pools"/name,start,min(start+width,count)])
        db.commit()

if __name__=="__main__":
    main()
