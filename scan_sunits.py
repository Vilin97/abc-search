"""Check the published 53-smooth census with exact integer arithmetic."""
from heapq import heappush,heapreplace
import json
from math import gcd,log
from pathlib import Path
import struct
from runner import FLOOR,RUN
from verify import publish

def main():
    best=[]
    maximum=above=count=0
    with Path("sources/sunit-53.txt").open() as source, (RUN/"pools"/"sunit-census.bin").open("wb") as seeds:
        for line in source:
            if not line.strip() or line.startswith("#"):
                continue
            terms=line.split()
            r=int(terms[0][:-1])
            a,b,c=map(int,terms[1:6:2])
            if a+b!=c or a>b or gcd(a,b)!=1:
                raise ValueError(f"invalid census row at {count+1}")
            count+=1
            maximum=max(maximum,c)
            if c<FLOOR:
                if 1000<=c<=2**63-1 and log(c)>=1.02*log(r):
                    seeds.write(struct.pack("<QQ",c,a))
                continue
            if c>FLOOR:
                above+=1
                if c*c>r**3:
                    publish(a,b,c,"von Känel and Matschke 53-smooth census",RUN/f"published-qualifier-{c}.json")
                row=(log(c)/log(r),a,b,c,r)
                if len(best)<15:
                    heappush(best,row)
                elif row>best[0]:
                    heapreplace(best,row)
    if count!=1663449:
        raise ValueError(f"incomplete census, got {count} rows")
    result={"total":count,"max_c":maximum,"above_size_cutoff":above,"best_above_size":sorted(best,reverse=True)}
    (RUN/"sunit-census-check.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result)

if __name__=="__main__":
    main()
