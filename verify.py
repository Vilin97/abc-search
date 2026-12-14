"""Build and check standalone Lucas primality and ABC certificates."""
import argparse
import fcntl
from decimal import Decimal, localcontext
import json
from math import gcd, prod
import os
from pathlib import Path

BOUND = 613474845886230468750

def require(condition, message):
    if not condition:
        raise ValueError(message)

def normalize(factors):
    return sorted((int(p),int(e)) for p,e in factors.items())

def build_certificate(a, b, c, source):
    from sympy import factorint
    certificates = {}

    def prove(p):
        if str(p) in certificates:
            return
        if p == 2:
            certificates["2"] = {"factors": [], "witness": 1}
            return
        factors = normalize(factorint(p-1))
        for q,_ in factors:
            prove(q)
        for g in range(2, p):
            if pow(g,p-1,p) != 1:
                continue
            if all(gcd(pow(g,(p-1)//q,p)-1,p) == 1 for q,_ in factors):
                certificates[str(p)] = {"factors":factors,"witness":g}
                return
        raise ArithmeticError(f"no Lucas witness for {p}")

    factorizations = [normalize(factorint(n)) for n in (a,b,c)]
    for factors in factorizations:
        for p,_ in factors:
            prove(p)
    radical = prod(p for factors in factorizations for p,_ in factors)
    with localcontext() as context:
        context.prec = 60
        quality = str(Decimal(c).ln()/Decimal(radical).ln())
    return {
        "triple":[a,b,c], "factorizations":factorizations, "primality":certificates,
        "radical":radical,"quality":quality,"c_squared_minus_radical_cubed":c*c-radical**3,
        "source":str(source),
    }

def verify(certificate, cutoff=BOUND):
    accepted = {2}
    proofs = certificate["primality"]

    def prove(p):
        if p in accepted:
            return
        require(p > 2 and p % 2 == 1, "invalid odd prime")
        proof = proofs[str(p)]
        factors = proof["factors"]
        g = proof["witness"]
        require(1 < g < p, "Lucas witness out of range")
        require(bool(factors), "missing p-1 factorization")
        distinct = set()
        for q,e in factors:
            require(1 < q < p and e >= 1 and q not in distinct, "invalid p-1 factorization")
            distinct.add(q)
            prove(q)
        require(prod(q**e for q,e in factors) == p-1, "p-1 factorization mismatch")
        require(pow(g,p-1,p) == 1, "Lucas main congruence failed")
        for q,_ in factors:
            require(gcd(pow(g,(p-1)//q,p)-1,p) == 1, "Lucas gcd condition failed")
        accepted.add(p)

    a,b,c = certificate["triple"]
    require(0 < a <= b and a+b == c and c > cutoff and gcd(a,b) == 1, "triple requirements failed")
    factorizations = certificate["factorizations"]
    require(len(factorizations) == 3, "need three factorizations")
    radical = 1
    used = set()
    for n,factors in zip((a,b,c),factorizations,strict=True):
        for p,e in factors:
            require(e >= 1 and p not in used, "invalid or repeated factor")
            used.add(p)
            prove(p)
            radical *= p
        require(prod(p**e for p,e in factors) == n, "factorization mismatch")
    difference = c*c-radical**3
    require(difference > 0, "quality threshold failed")
    require(radical == certificate["radical"], "radical mismatch")
    require(difference == certificate["c_squared_minus_radical_cubed"], "integer margin mismatch")
    with localcontext() as context:
        context.prec = 60
        quality = Decimal(c).ln()/Decimal(radical).ln()
        require(Decimal(certificate["quality"]) == quality, "quality mismatch")
    return quality

def publish(a,b,c,source,destination):
    certificate = build_certificate(a,b,c,source)
    verify(certificate)
    lock = destination.with_suffix(".lock")
    with lock.open("a") as guard:
        fcntl.flock(guard,fcntl.LOCK_EX)
        if destination.exists():
            verify(json.loads(destination.read_text()))
            return
        temporary = destination.with_suffix(".tmp")
        with temporary.open("w") as file:
            json.dump(certificate,file,indent=2)
            file.write("\n")
            file.flush()
            os.fsync(file.fileno())
        os.replace(temporary,destination)
        directory=os.open(destination.parent,os.O_DIRECTORY)
        try:
            os.fsync(directory)
        finally:
            os.close(directory)

def self_test():
    a = 7**2*41**2*311**3
    b = 11**16*13**2*79
    c = 2*3**3*5**23*953
    certificate = build_certificate(a,b,c,"published control")
    quality = verify(certificate,cutoff=BOUND-1)
    require(certificate["radical"] == 28828335646110,"control radical mismatch")
    for wrong in (dict(certificate, radical=1), dict(certificate, quality="1.5")):
        try:
            verify(wrong,cutoff=BOUND-1)
        except ValueError:
            continue
        raise ValueError("accepted a corrupted certificate")
    try:
        verify(certificate)
    except ValueError:
        print(f"Nitaj control verified at q = {quality}, and excluded by the strict size cutoff")
        return
    raise ValueError("accepted a triple at the size cutoff")

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("file",nargs="?",type=Path)
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    if args.self_test:
        self_test()
    elif args.file:
        print("Valid abc certificate, quality", verify(json.loads(args.file.read_text())))
    else:
        parser.error("supply a certificate or --self-test")
