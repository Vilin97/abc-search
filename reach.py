"""Search exact algebraic identities on curated ABC triples."""
import argparse
import json
import math
import sys

SEEDS = [
    (2, 3**10 * 109, 23**5),
    (11**2, 3**2 * 5**6 * 7**3, 2**21 * 23),
    (19 * 1307, 7 * 29**2 * 31**8, 2**8 * 3**22 * 5**4),
    (283, 5**11 * 13**2, 2**8 * 3**8 * 17**3),
    (1, 2*3**7, 5**4*7),
    (7**3, 3**10, 2**11*29),
    (7**2*41**2*311**3, 11**16*13**2*79, 2*3**3*5**23*953),
    (5**3, 2**9*3**17*13**2, 11**5*17*31**3*137),
    (13*19**6, 2**30*5, 3**13*11**2*31),
    (3**18*23*2269, 17**3*29*31**8, 2**10*5**2*7**15),
    (13**10*37**2, 3**7*19**5*71**4*223, 2**26*5**12*1873),
    (239, 5**8*17**3, 2**10*37**4),
    (1, 8, 9),
    (5, 27, 32),
    (32, 49, 81),
]
FLOOR = 613474845886230468750

def candidates(a, b, c):
    for d, e, f in ((a,b,c), (b,a,c), (c,-a,b), (c,-b,a), (-a,c,b), (-b,c,a)):
        for n in range(2, 10):
            yield d**n, (f**n-d**n) // e, f**n, e
        yield (d-e)**2, 4*d*e, f*f, 1
        yield (d-e)**3, e*(3*d*d+e*e), d*(d*d+3*e*e), 2
        yield (d+2*e)**3, (d-e)**2*(2*d+e)**2, e*e*(27*d*d+27*d*e+4*e*e), 1

def score(a,b,c, lowest):
    from sympy import factorint
    all_fixed = []
    for n in (a,b,c):
        factors = factorint(n, limit=1000)
        all_fixed.append(factors)
    rad_upper = math.prod(k for factors in all_fixed for k in factors)
    q_lower = math.log(c) / math.log(rad_upper)
    if q_lower >= lowest:
        return q_lower, rad_upper, all_fixed

def run(extra_path=None):
    if extra_path:
        with open(extra_path) as f:
            seeds = SEEDS + [tuple(map(int, line.split()[:3])) for line in f if line.strip()]
    else:
        seeds = SEEDS
    seen = set()
    for a,b,c in seeds:
        assert a+b == c, (a,b,c)
        for x, y, z, multiplier in candidates(a,b,c):
            if z != x + y*multiplier:
                continue
            values = sorted(map(abs, (x,y*multiplier,z)))
            divisor = math.gcd(*values)
            triple = tuple(x//divisor for x in values)
            if triple[0] == 0 or triple[2] <= FLOOR or triple in seen:
                continue
            seen.add(triple)
            record = score(*triple, 1.25)
            if record:
                q,r, factors = record
                print(json.dumps({"triple":triple,"quality_lower":q,"rad_upper":int(r),"partial_factors":[{int(p):int(e) for p,e in f.items()} for f in factors]}),flush=True)
    print(f"tested {len(seen)} identities", file=sys.stderr,flush=True)

if __name__ == "__main__":
    args=argparse.ArgumentParser()
    args.add_argument("--extra")
    run(args.parse_args().extra)
