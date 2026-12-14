"""Use small combinations of published Mordell points to generate new triples."""
import argparse
from functools import lru_cache
import itertools
import math
from pathlib import Path
import random
import re
from struct import Struct
import sys
import time
from gmpy2 import is_power, iroot, mpq, remove
from runner import FLOOR, trial_primes

ROOT=Path(__file__).resolve().parent
TRIAL=trial_primes(509)
PACKED_PAIR=Struct("<QQ")
QUADRATICS=((20,108),(18,108),(36,108),(0,-108))

def points():
    curves={}
    for rank in (1,2,3,4):
        for line in (ROOT/"sources"/f"mordell-{rank}.txt").read_text().splitlines():
            if match:=re.match(r"# a = (-?\d+):",line):
                d=int(match.group(1))
                curves.setdefault(d,[])
            elif line.startswith("("):
                x,y=map(mpq,line[1:-1].split(","))
                if y*y!=x*x*x+d:
                    raise ValueError("invalid Mordell source point")
                curves[d].append((x,y))
    return sorted(curves.items())

def add_points(p,q):
    if p is None:
        return q
    if q is None:
        return p
    x,y=p
    z,w=q
    if x==z:
        if y+w==0:
            return None
        slope=3*x*x/(2*y)
    else:
        slope=(w-y)/(z-x)
    result=slope*slope-x-z
    return result,slope*(x-result)-y

def negate(p):
    return None if p is None else (p[0],-p[1])

def generate(base,limit):
    seeds=sorted(set(base),key=lambda p:p[0].numerator.bit_length()+p[0].denominator.bit_length())
    yield from seeds
    seeds=seeds[:limit]
    doubles={}
    for p in seeds:
        current=p
        for _ in range(3):
            current=add_points(current,p)
            yield current
        doubles[p]=add_points(p,p)
    for p,q in itertools.combinations(seeds,2):
        for z in (q,negate(q),doubles[q],negate(doubles[q])):
            yield add_points(p,z)
        yield add_points(doubles[p],q)
        yield add_points(doubles[p],negate(q))
    for p,q,r in itertools.combinations(seeds[:8],3):
        yield add_points(add_points(p,q),r)
        yield add_points(add_points(p,q),negate(r))
        yield add_points(add_points(p,negate(q)),r)
        yield add_points(add_points(p,negate(q)),negate(r))

def simple_rad(n):
    radical=1
    for p in TRIAL:
        if n%p==0:
            n,_=remove(n,p)
            radical*=p
            if n==1:
                return radical
    while n>1 and is_power(n):
        for k in TRIAL:
            if k>=n.bit_length():
                return radical*n
            base,exact=iroot(n,k)
            if exact:
                n=base
                break
        else:
            break
    return int(radical*n)

def normalize(x,y,z):
    a,b,c=sorted(map(abs,(x,y,z)))
    if not a or a+b!=c:
        return
    d=math.gcd(a,b)
    a,b,c=a//d,b//d,c//d
    if c>FLOOR and c.bit_length()<=178:
        return a,b,c

def check(d,p,quality):
    x,y=p
    root=math.isqrt(int(x.denominator))
    if root*root!=x.denominator or root**3!=y.denominator:
        return []
    u,v,w=map(int,(x.numerator,y.numerator,root))
    output=[]
    originals=(u**3,d*w**6,v**2)
    factor_bases=(abs(u),abs(d),w,abs(v))
    cases=[(originals,factor_bases)]
    if d<0 and (-d)%432==0:
        k=math.isqrt(-d//432)
        if k and -d==432*k*k and x:
            left=(36*k+y)/(6*x)
            right=(36*k-y)/(6*x)
            denom=math.lcm(left.denominator,right.denominator)
            a,b=int(left*denom),int(right*denom)
            cases.append(((a**3,b**3,k*denom**3),(abs(a),abs(b),k,denom)))
    for triple,bases in cases:
        result=normalize(*triple)
        if not result:
            continue
        a,b,c=result
        estimate=1
        for n in bases:
            if n:
                r=simple_rad(n)
                for value in result:
                    estimate=math.lcm(estimate,math.gcd(r,value))
        q=math.log(c)/math.log(estimate)
        if q>=quality:
            output.append((a,b,c,estimate,q))
    return output

@lru_cache(maxsize=32768)
def seed_radical(value):
    return int(simple_rad(value))

def doubling_lifts(a,b,threshold):
    c=a+b
    base_radical=math.lcm(2,seed_radical(a),seed_radical(b),seed_radical(c))
    for u,v in ((a,b),(b,a),(-a,c),(c,-a),(-b,c),(c,-b)):
        linear=v-8*u
        quadratic=v*v+20*u*v-8*u*u
        if not linear or not quadratic:
            continue
        first,second,square=v*linear**3,64*u*(u+v)**3,quadratic**2
        # The duplication formula on Y^2 = X^3 + u*v^2*(u+v)^3 gives this identity.
        if first+second!=square:
            raise ValueError("invalid elliptic doubling identity")
        x,y,z=sorted(map(abs,(first,second,square)))
        common=math.gcd(x,y)
        triple=x//common,y//common,z//common
        if triple[2]<=FLOOR:
            continue
        log_large=math.log(triple[2])
        budget=log_large/threshold
        radical=math.prod(math.gcd(base_radical,n) for n in triple)
        if math.log(radical)>budget:
            continue
        for piece in (abs(linear),abs(quadratic)):
            surviving=math.prod(math.gcd(piece,n) for n in triple)
            common=math.gcd(surviving,radical)
            while common>1:
                surviving//=common
                common=math.gcd(surviving,radical)
            if surviving>1:
                radical*=int(simple_rad(surviving))
            if math.log(radical)>budget:
                break
        else:
            yield *triple,radical,log_large/math.log(radical)

def lift_corpus(path,start,end,quality):
    tested=reported=0
    since=time.monotonic()
    with Path(path).open("rb") as source:
        source.seek(start*PACKED_PAIR.size)
        for _ in range(start,end):
            record=source.read(PACKED_PAIR.size)
            if not record:
                break
            c,a=PACKED_PAIR.unpack(record)
            if not a or a>=c:
                continue
            tested+=6
            for result in doubling_lifts(a,c-a,quality):
                print(*result,"elliptic-lift",flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-since:.6f}",file=sys.stderr,flush=True)

def pell_lift_inputs(d,steps):
    # Every positive orbit of x² - 6w² = 3d² has exactly one representative
    # with sqrt(3)d <= x + w sqrt(6) < (5 + 2 sqrt(6)) sqrt(3)d.
    norm=3*d*d
    max_w=math.isqrt(4*norm-1)
    for w in range(max_w+1):
        target=norm+6*w*w
        x=math.isqrt(target)
        if x*x!=target:
            continue
        common=math.gcd(d,x,w)
        while common%2==0:
            common//=2
        while common%3==0:
            common//=3
        if common!=1:
            continue
        for _ in range(steps):
            for offset in (d,-d):
                a,remainder=divmod(x-3*offset,36)
                if remainder==0 and a>0 and math.gcd(a,d)==1:
                    yield a,offset,w
            x,w=5*x+12*w,2*x+5*w

def fourth_power_lift(a,b,c,d,w,quality):
    terms=b*d**3,64*a*c**3,w**4
    if terms[0]+terms[1]!=terms[2]:
        raise ValueError("invalid fourth-power lift")
    x,y,z=sorted(map(abs,terms))
    if not x or z<=FLOOR:
        return
    common=math.gcd(x,y)
    triple=x//common,y//common,z//common
    if triple[2]<=FLOOR:
        return
    log_large=math.log(triple[2])
    budget=log_large/quality
    radical=2
    for piece in (d,a,w,b,c):
        surviving=math.prod(math.gcd(piece,n) for n in triple)
        if surviving>1:
            radical=math.lcm(radical,seed_radical(surviving))
        if math.log(radical)>budget:
            return
    return *triple,radical,log_large/math.log(radical)

def pell_lifts(start,end,quality,steps):
    tested=reported=0
    since=time.monotonic()
    for d in range(max(1,start),end):
        for a,offset,w in pell_lift_inputs(d,steps):
            tested+=1
            result=fourth_power_lift(a,8*a+offset,9*a+offset,offset,w,quality)
            if result:
                print(*result,"elliptic-pell",flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-since:.6f}",file=sys.stderr,flush=True)

@lru_cache(maxsize=16384)
def quadratic_roots(form,p,e):
    linear,constant=form
    if e==1:
        return tuple(r for r in range(p) if (r*r+linear*r+constant)%p==0)
    modulus=p**(e-1)
    roots=[]
    for r in quadratic_roots(form,p,e-1):
        value=(r*r+linear*r+constant)//modulus
        digit=-value*pow(2*r+linear,-1,p)%p
        roots.append(r+modulus*digit)
    return tuple(roots)

def lift_parameters(u,v):
    # This substitution makes b² + 20ab - 8a² equal to (u² - 108v²)².
    square=u*u
    product=u*v
    constant=108*v*v
    return (-2*product,square+20*product+constant,square+18*product+constant,
            square+36*product+constant,square-constant)

def reduce_parameters(modulus,residue,u_factor,v_factor,slope,weight):
    scale=1<<32
    # Express the basis in the original coordinates and bias one real slope.
    a=(u_factor*modulus,0)
    b=(u_factor*residue,v_factor)
    def dot(a,b):
        return (scale*scale*a[1]*b[1]+
                weight*(scale*a[0]-slope*a[1])*(scale*b[0]-slope*b[1]))
    while True:
        aa=dot(a,a)
        if dot(b,b)<aa:
            a,b=b,a
            aa=dot(a,a)
        cross=dot(a,b)
        if 2*abs(cross)<=aa:
            return a,b
        quotient=(2*cross+aa)//(2*aa)
        b=(b[0]-quotient*a[0],b[1]-quotient*a[1])

def conic_lifts(seed,trials,quality,width):
    rng=random.Random(seed)
    primes=trial_primes(467)[2:]
    admissible=[tuple(p for p in primes if quadratic_roots(form,p,1)) for form in QUADRATICS]
    scale=1<<32
    offset=math.isqrt(216*scale*scale)
    root=math.isqrt(108*scale*scale)
    slopes=(0,0,root,-root,offset-18*scale,-offset-18*scale)
    coefficients=[(s,t) for s in range(width+1) for t in range(-width,width+1)
                  if (s or t>0) and math.gcd(s,t)==1]
    tested=reported=0
    since=time.monotonic()
    for k in range(trials):
        digits=rng.uniform(6,13)
        splits=rng.sample(range(1,19),3)
        heights=[digits*f/19 for f in (b-a for a,b in itertools.pairwise([0,*sorted(splits),19]))]
        rng.shuffle(heights)
        support=set()
        local=[]
        for form,choices,height in zip(QUADRATICS,admissible,heights,strict=True):
            p=rng.choice(choices[:rng.choice((7,13,32,len(choices)))])
            while p in support:
                p=rng.choice(choices)
            support.add(p)
            e=max(2,round(height/math.log10(p)))
            local.append((p**e,quadratic_roots(form,p,e)))
        u_factor=v_factor=1
        if k%4:
            p=rng.choice(tuple(p for p in primes[:16] if p not in support))
            u_factor=p**rng.randint(1,3)
        if k%5==0:
            p=rng.choice(tuple(p for p in (2,3,*primes[:12]) if p not in support and u_factor%p))
            v_factor=p**rng.randint(1,3)
        states=[0]
        modulus=1
        for q,roots in local:
            inverse=pow(modulus,-1,q)
            states=[r+modulus*((t-r)*inverse%q) for r in states for t in roots]
            modulus*=q
        adjust=v_factor*pow(u_factor,-1,modulus)%modulus
        slope=rng.choice(slopes)
        weight=rng.choice((1,1,4,36,324))
        for residue in states:
            a,b=reduce_parameters(modulus,residue*adjust%modulus,u_factor,v_factor,slope,weight)
            for s,t in coefficients:
                u,v=s*a[0]+t*b[0],s*a[1]+t*b[1]
                if not u or not v or math.gcd(u,v)!=1:
                    continue
                tested+=1
                result=fourth_power_lift(*lift_parameters(u,v),quality)
                if result:
                    print(*result,"elliptic-conic",flush=True)
                    reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-since:.6f}",file=sys.stderr,flush=True)

def main(start,end,quality,limit):
    all_curves=points()
    tested=reported=0
    since=time.monotonic()
    for d,base in all_curves[start:end]:
        seen=set()
        for p in generate(base,limit):
            if p is None or p[0] in seen:
                continue
            seen.add(p[0])
            tested+=1
            for row in check(d,p,quality):
                print(*row,"elliptic",flush=True)
                reported+=1
    print(f"tested {tested} reported {reported} seconds {time.monotonic()-since:.6f}",file=sys.stderr,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("start",type=int)
    parser.add_argument("end",type=int)
    parser.add_argument("quality",type=float)
    parser.add_argument("limit",type=int)
    source=parser.add_mutually_exclusive_group()
    source.add_argument("--lift-file")
    source.add_argument("--pell",action="store_true")
    source.add_argument("--conic",action="store_true")
    source.add_argument("--j-family",type=int,choices=(5,7,13))
    parser.add_argument("--j-grid",action="store_true")
    args=parser.parse_args()
    if args.lift_file:
        lift_corpus(args.lift_file,args.start,args.end,args.quality)
    elif args.pell:
        pell_lifts(args.start,args.end,args.quality,args.limit)
    elif args.conic:
        conic_lifts(args.start,args.end,args.quality,args.limit)
    elif args.j_family:
        from modular_curves import grid,modular_samples,run
        parameters=grid(args.start,args.end,args.limit) if args.j_grid else modular_samples(
            args.j_family,args.start,args.end,args.limit)
        run(args.j_family,parameters,args.quality,also_isogenous=not args.j_grid)
    else:
        main(args.start,args.end,args.quality,args.limit)
