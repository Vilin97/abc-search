"""Simultaneous real and p-adic approximation in S-unit exponent lattices."""
import argparse
from functools import lru_cache
from itertools import combinations
import math
import random
import sys
import time

from fpylll import IntegerMatrix, LLL
from gmpy2 import gcdext, iroot, is_power, remove

from runner import FLOOR, trial_primes

TRIAL = trial_primes(383)

@lru_cache(maxsize=100)
def primitive_root(p):
    for g in range(2,p):
        if len({pow(g,k,p) for k in range(p-1)}) == p-1:
            if pow(g,p-1,p*p)==1:
                g+=p
            return g
    raise ValueError(f"{p} must be an odd prime")

@lru_cache(maxsize=20000)
def local_log(p,k,q):
    g=primitive_root(p)
    x=next(e for e in range(p-1) if pow(g,e,p)==q%p)
    modulus=p
    order=p-1
    for _ in range(1,k):
        next_modulus=modulus*p
        digit=(q*pow(g,-x,next_modulus)%next_modulus-1)//modulus
        generator=(pow(g,order,next_modulus)-1)//modulus
        x += (digit*pow(generator,-1,p)%p)*order
        order *= p
        modulus=next_modulus
    assert pow(g,x,modulus)==q%modulus
    return x

@lru_cache(maxsize=100)
def binary_inverse_powers(k):
    modulus=1<<k
    power=pow(5,-1,modulus)
    inverse_powers=[]
    for _ in range(k-2):
        inverse_powers.append(power)
        power=power*power%modulus
    return tuple(inverse_powers)

@lru_cache(maxsize=32000)
def binary_log(k,q):
    if k<2 or q%2==0:
        raise ValueError("binary logarithms need an odd unit modulo at least four")
    mask=(1<<k)-1
    sign=int(q%4==3)
    unit=(-q if sign else q)&mask
    exponent=0
    for i,inverse in enumerate(binary_inverse_powers(k)):
        if unit&(1<<(i+2)):
            exponent|=1<<i
            unit=(unit*inverse)&mask
    return exponent,sign

def reduced_lattice(p,k,support,distance):
    modulus=p**k
    order=(modulus//p)*(p-1)//2
    logs=[local_log(p,k,q)%order for q in support]
    index=next((i for i,x in enumerate(logs) if math.gcd(x,order)==1),None)
    if index is None:
        return None
    inverse=pow(logs[index],-1,order)
    dim=len(support)
    precision=1<<36
    weight=[round(precision*math.log(q)) for q in support]
    # LLL balances the weighted exponent norm with the logarithmic gap of the
    # ratio. Rows are exact in the modular constraint, and the gap is scored
    # again from integer powers at the end.
    closeness=[round(precision*distance*math.log(q)) for q in support]
    matrix=IntegerMatrix(dim,dim+1)
    for i in range(dim):
        if i==index:
            matrix[i,i]=weight[i]*order
            matrix[i,dim]=closeness[i]*order
        else:
            coeff=(-logs[i]*inverse)%order
            if coeff>order//2:
                coeff-=order
            matrix[i,i]=weight[i]
            matrix[i,index]=weight[index]*coeff
            matrix[i,dim]=closeness[i]+closeness[index]*coeff
    LLL.reduction(matrix)
    return matrix,weight

def lattice(p,k,support,distance):
    result=reduced_lattice(p,k,support,distance)
    if result is None:
        return None
    matrix,weight=result
    dim=len(weight)
    return [[int(matrix[i,j])//weight[j] for j in range(dim)] for i in range(dim)]

def align_congruence(basis,logs,order):
    projections=[sum(x*g for x,g in zip(row,logs))%order for row in basis]
    for i in range(1,len(basis)):
        a,b=projections[0],projections[i]
        if not b:
            continue
        gcd,u,v=map(int,gcdext(a,b))
        first,other=basis[0],basis[i]
        a//=gcd
        b//=gcd
        basis[0]=[u*x+v*y for x,y in zip(first,other)]
        basis[i]=[a*y-b*x for x,y in zip(first,other)]
        projections[0]=gcd
    return projections[0]

def impose_congruence(basis,logs,order):
    projected=align_congruence(basis,logs,order)
    index=order//math.gcd(order,projected)
    basis[0]=[x*index for x in basis[0]]

def projective_constraints(prime_powers,support):
    signs=[]
    for p,e in prime_powers:
        if p==2:
            logs,parity=zip(*(binary_log(e,q) for q in support))
            order=1<<(e-2)
            signs.append((parity,1))
        else:
            logs=[local_log(p,e,q) for q in support]
            order=p**(e-1)*(p-1)//2
            signs.append((logs,order))
        yield logs,order
    first,first_order=signs[0]
    for other,other_order in signs[1:]:
        common=math.lcm(first_order,other_order)
        parity=[a*(common//first_order)-b*(common//other_order)
                for a,b in zip(first,other,strict=True)]
        yield parity,2*common

def weighted_basis(basis,support,distance):
    precision=1<<40
    weights=[round(precision*math.log(p)) for p in support]
    closeness=[round(precision*distance*math.log(p)) for p in support]
    matrix=IntegerMatrix.from_matrix([
        [x*w for x,w in zip(row,weights)]+[sum(x*w for x,w in zip(row,closeness))]
        for row in basis])
    LLL.reduction(matrix)
    return matrix,weights,closeness

def projective_lattice(prime_powers,support,distance):
    dim=len(support)
    basis=[[int(i==j) for i in range(dim)] for j in range(dim)]
    for logs,order in projective_constraints(prime_powers,support):
        impose_congruence(basis,logs,order)
    matrix,weights,_=weighted_basis(basis,support,distance)
    return matrix,weights

def affine_projective_lattice(prime_powers,support,distance,fixed):
    free=[i for i in range(len(support)) if i not in fixed]
    dim=len(free)
    basis=[[int(i==j) for i in range(dim)] for j in range(dim)]
    offset=[0]*dim
    for logs,order in projective_constraints(prime_powers,support):
        coefficients=[logs[i] for i in free]
        projected=align_congruence(basis,coefficients,order)
        residual=(-sum(logs[i]*e for i,e in fixed.items())-
                  sum(l*e for l,e in zip(coefficients,offset)))%order
        common=math.gcd(projected,order)
        if residual%common:
            return
        index=order//common
        if index>1:
            shift=(residual//common)*pow(projected//common,-1,index)%index
            if shift>index//2:
                shift-=index
            offset=[x+shift*y for x,y in zip(offset,basis[0])]
        basis[0]=[x*index for x in basis[0]]
    matrix,weights,closeness=weighted_basis(basis,[support[i] for i in free],distance)
    real_target=-sum(v*e for v,e in zip(closeness,offset))
    real_target-=sum(round((1<<40)*distance*math.log(support[i]))*e for i,e in fixed.items())
    return free,offset,matrix,weights,real_target

def crt_lattice(prime_powers,support,distance):
    (p,e),(q,f)=prime_powers
    p_half=p**(e-1)*(p-1)//2
    q_half=q**(f-1)*(q-1)//2
    p_logs=[local_log(p,e,s) for s in support]
    q_logs=[local_log(q,f,s) for s in support]
    dim=len(support)
    basis=[[int(i==j) for j in range(dim)] for i in range(dim)]
    impose_congruence(basis,p_logs,p_half)
    # The second constraint makes both local signs equal. With the first
    # dot product a multiple of p_half, it forces the second to be the same
    # multiple of q_half modulo 2*q_half.
    common=math.lcm(p_half,q_half)
    parity=[a*(common//p_half)-b*(common//q_half) for a,b in zip(p_logs,q_logs)]
    impose_congruence(basis,parity,2*common)
    precision=1<<36
    weight=[round(precision*math.log(s)) for s in support]
    closeness=[round(precision*distance*math.log(s)) for s in support]
    weighted=IntegerMatrix.from_matrix([
        [x*w for x,w in zip(row,weight)]+[sum(x*w for x,w in zip(row,closeness))]
        for row in basis])
    LLL.reduction(weighted)
    return [[int(weighted[i,j])//weight[j] for j in range(dim)] for i in range(dim)]

def coefficient_vectors(basis, style, rng):
    yield from basis
    for a,b in combinations(basis,2):
        for sign in (1,-1):
            yield [x+sign*y for x,y in zip(a,b)]
        if style>=1:
            for m,n in ((2,1),(2,-1),(1,2),(1,-2)):
                yield [m*x+n*y for x,y in zip(a,b)]
    for _ in range(style*10):
        coeff=rng.choices((-2,-1,0,1,2),weights=(1,3,6,3,1),k=len(basis))
        yield [sum(v*c for v,c in zip(column,coeff)) for column in zip(*basis)]

def score(left,right,forced_primes,modulus,pair_rad,min_quality,max_bits=150):
    neg=(left-right)%modulus==0
    z=abs(left-right) if neg else left+right
    c=max(left,right) if neg else z
    if not z or c<=FLOOR or c.bit_length()>max_bits:
        return
    assert z%modulus==0
    n=z
    radical=pair_rad
    for prime in forced_primes:
        n,_=remove(n,prime)
        radical*=prime
    bound=math.log(c)/min_quality
    if math.log(radical)>bound:
        return
    for q in TRIAL:
        if n%q==0:
            n,_=remove(n,q)
            radical*=q
            if math.log(radical)>bound:
                return
    while n>1 and math.log(int(radical*n))>bound and is_power(n):
        for exponent in TRIAL:
            if exponent>=n.bit_length():
                return
            root, exact=iroot(n,exponent)
            if exact:
                n=root
                break
        else:
            return
    radical=int(radical*n)
    if math.log(radical)>bound:
        return
    a=min(left,right) if not neg else min(z,left,right)
    b=c-a
    return a,b,c,radical,math.log(c)/math.log(radical)

def run(seed,trials,style,quality,max_bits=150,prime_cap=193,mod_digits=13,crt=False,two_adic=False):
    rng=random.Random(seed)
    ps=trial_primes(prime_cap)
    weights=[1/math.sqrt(p) for p in ps]
    reported=tested=0
    started=time.monotonic()
    local_primes=ps[1:min(len(ps),18+mod_digits//2)]
    method="mult-two-crt" if two_adic and crt else ("mult-two" if two_adic else ("mult-crt" if crt else "mult"))
    for _ in range(trials):
        if two_adic:
            primes=(2,*rng.sample(local_primes,rng.choice((1,1,1,2)))) if crt else (2,)
            digits=rng.uniform(6 if not crt else 9,mod_digits)
            shares=[rng.uniform(.6,1.7) for _ in primes]
            total=sum(shares)
            powers=tuple((p,max(2,round(digits*f/(total*math.log10(p))))) for p,f in zip(primes,shares))
        elif crt:
            p,q=rng.sample(local_primes,2)
            total=rng.uniform(8,mod_digits)
            share=rng.uniform(.28,.72)
            powers=((p,max(2,round(total*share/math.log10(p)))),
                    (q,max(2,round(total*(1-share)/math.log10(q)))))
        else:
            p=rng.choice(local_primes)
            power=rng.randint(math.ceil(6/math.log10(p)),math.floor(mod_digits/math.log10(p)))
            powers=((p,power),)
        forced_primes=tuple(p for p,_ in powers)
        modulus=math.prod(p**e for p,e in powers)
        dim=rng.randint(4,10)
        support=set()
        while len(support)<dim:
            q=rng.choices(ps,weights)[0]
            if q not in forced_primes:
                support.add(q)
        support=tuple(sorted(support))
        distance=rng.choice((1,10,100,1000,10000,100000))
        if two_adic:
            matrix,exponent_weights=projective_lattice(powers,support,distance)
            basis=[[int(matrix[i,j])//exponent_weights[j] for j in range(dim)] for i in range(dim)]
        else:
            basis=crt_lattice(powers,support,distance) if crt else lattice(p,power,support,distance)
        if basis is None:
            continue
        for vector in coefficient_vectors(basis,style,rng):
            bits=max(sum(abs(e)*math.log2(q) for e,q in zip(vector,support) if e>0),
                     sum(abs(e)*math.log2(q) for e,q in zip(vector,support) if e<0))
            if not 67 < bits < max_bits:
                continue
            left=right=rad=1
            for e,q in zip(vector,support):
                if e>0:
                    left*=q**e
                    rad*=q
                elif e<0:
                    right*=q**(-e)
                    rad*=q
            tested+=1
            result=score(left,right,forced_primes,modulus,rad,quality,max_bits=max_bits)
            if result:
                print(*result,method,flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-started:.6f}",
          file=sys.stderr,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("seed",type=int)
    parser.add_argument("trials",type=int)
    parser.add_argument("style",type=int)
    parser.add_argument("quality",type=float)
    parser.add_argument("--max-bits",type=int,default=150)
    parser.add_argument("--prime-cap",type=int,default=193)
    parser.add_argument("--mod-digits",type=int,default=13)
    parser.add_argument("--crt",action="store_true")
    parser.add_argument("--two-adic",action="store_true")
    args=parser.parse_args()
    run(args.seed,args.trials,args.style,args.quality,args.max_bits,args.prime_cap,args.mod_digits,args.crt,args.two_adic)
