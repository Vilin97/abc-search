"""Replenish the persistent ABC search from completed shards and exact results."""
from collections import Counter
from datetime import datetime, timezone
import heapq
import json
import math
import os
import random
import time

from runner import RUN, WINNER, add, catalogue_triples, connection, prefix, trial_primes
from refine import pool

PRIMES=trial_primes(1601)

def best(db):
    rows=db.execute("SELECT name FROM work WHERE state='done' AND reported>0").fetchall()
    values={}
    for row in rows:
        log=RUN/"candidates"/(row["name"]+".txt")
        try:
            with log.open() as lines:
                for line in lines:
                    a,b,c,r,q,method=line.split()
                    key=(int(a),int(b),int(c))
                    if float(q)>values.get(key,(0,))[0]:
                        values[key]=(float(q),int(r),method,row["name"])
        except FileNotFoundError:
            continue
    top=heapq.nlargest(20,values,key=lambda triple:values[triple][0])
    known=catalogue_triples()
    return [{"triple":list(t),"quality_lower_bound":values[t][0],"radical_upper_bound":values[t][1],
             "method":values[t][2],"checkpoint":values[t][3],"in_catalogue":t in known} for t in top]

def snapshot(db, candidates):
    state=[dict(row) for row in db.execute("""SELECT kind,state,count(*) AS jobs,
        coalesce(sum(tested),0) AS tested,coalesce(sum(reported),0) AS reported,
        round(coalesce(sum(seconds),0),2) AS elapsed_shard_seconds
        FROM work GROUP BY kind,state""")]
    data={"timestamp":datetime.now(timezone.utc).isoformat(),
          "certificate_exists":WINNER.exists(),"jobs":state,"best":candidates}
    destination=RUN/"progress.json"
    temporary=destination.with_suffix(".tmp")
    temporary.write_text(json.dumps(data,indent=2)+"\n")
    os.replace(temporary,destination)

def extend(db,epoch,candidates):
    rng=random.Random(182761094347+83127*epoch)
    families=Counter(t["method"] for t in candidates if not t["in_catalogue"])
    available=["wide21.bin","wide23.bin","wide25.bin","wide27.bin","wide29.bin","band.bin"]
    if epoch in (0,2,5):
        # Widen the radical cap near the size boundary. Defer high decades to
        # other pools where these larger supports are less favorable.
        cap={0:22000,2:42000,5:64000}[epoch]
        name=f"below-23-{cap}.bin"
        pool(name,10**21,10**23,cap,1501)
        available.extend((name,name))
    for i in range(80+24*families["dual"]):
        name=rng.choice(available)
        selected=rng.sample(PRIMES[:50],rng.choice((1,1,2,2,3)))
        factorization=[]
        for p in selected:
            power=rng.randint(2,max(2,math.floor(math.log(3*10**7,p))))
            factorization.append(p**power)
        modulus=math.prod(factorization)
        if 100000<modulus<2**63:
            add(db,f"auto-{epoch:05}-dual-{i:03}",prefix("dual",name,1.35,997)+
                [modulus,math.prod(selected),rng.choice((8,16,32,64))])
    for i in range(64+8*families["lat"]):
        add(db,f"auto-{epoch:05}-lat-{i:03}",prefix("lat","lat-large.bin",1.34,997)+
            [rng.getrandbits(64),120000,rng.choice((2,3,4)),rng.randrange(3)])
    for i in range(55+8*families["line"]):
        band=rng.choice((21,21,23,25,27))
        filename=f"line{band}.bin"
        path=RUN/"pools"/filename
        if path.exists():
            p,q=rng.sample(PRIMES[:rng.choice((12,24,60))],2)
            e=max(3,round(rng.uniform(band-14,band-4)/math.log10(p)))
            f=max(3,round(rng.uniform(7,11.5)/math.log10(q)))
            mod=q**f
            mod_rad=q
            if i%3==0:
                third=rng.choice([r for r in PRIMES[:24] if r not in (p,q)])
                mod*=third**rng.randint(2,5)
                mod_rad*=third
            if mod<2**64:
                add(db,f"auto-{epoch:05}-line-{i:03}",prefix("line",filename,1.35,1601)+
                    [RUN/"pools"/"coeff-radical.bin",p**e,p,mod,mod_rad,10000000,0,path.stat().st_size//20])
    for i in range(80+12*families["mult"]):
        add(db,f"auto-{epoch:05}-mult-{i:03}",["mult",rng.getrandbits(64),2700,rng.randrange(3),1.34])
    for i in range(24+8*families["real-unit"]):
        add(db,f"auto-{epoch:05}-real-unit-{i:03}",
            ["real-unit",rng.getrandbits(64),2200,rng.randrange(3),1.34])
    for i in range(16):
        add(db,f"auto-{epoch:05}-long-mult-{i:03}",
            ["mult",rng.getrandbits(64),3200,rng.randrange(3),1.34,"--max-bits",170+epoch*8,
             "--prime-cap",min(1973,257+11*epoch),"--mod-digits",min(50,15+epoch//2)])
    for i in range(30+12*families["structured"]):
        n=rng.choice((3,3,4,5,7))
        p=rng.choice(PRIMES[:rng.choice((19,34,90))])
        cap=rng.choice((320,440)) if n==3 else rng.choice((144,204))
        if n==7:
            cap=min(cap,90)
        lo=rng.randrange(0,1700)
        ml=int(10**max(4,39/n-1))
        mh=int(10**min(19,68/n+1))
        add(db,f"auto-{epoch:05}-structured-{i:03}",prefix("structured","none",1.35,1103)+
            [lo,lo+70,cap,n,p,rng.choice((1,2,3)),ml,mh,rng.choice((1,1,2,7))])
    for i in range(100+20*families["padic"]):
        prime=rng.choice(PRIMES[:100])
        n=rng.choice((2,2,3,3,3,4,4,5,5,6,7,8,9,11))
        cap=rng.choice((512,768,1072,1392,1760,2048,2640))
        lo=max(1,cap-rng.randrange(24,min(cap,299)))
        end=min(cap+1,lo+32)
        lower=int(10**max(3,38/n-1))
        upper=int(10**min(19,74/n+1))
        add(db,f"auto-{epoch:05}-padic-{i:03}",prefix("padic","none",1.34,1103)+
            [lo,end,cap,prime,n,rng.choice((2,3,4)),lower,upper])
    for i in range(22+5*families["evolve"]):
        add(db,f"auto-{epoch:05}-evolve-{i:03}",["evolve",rng.getrandbits(64),3600,1.34])
    for i in range(24+5*families["round"]):
        band=rng.choice((21,21,21,23,25,27))
        filename=f"line{band}.bin"
        path=RUN/"pools"/filename
        if path.exists():
            p,q=rng.sample(PRIMES[:rng.choice((20,50,100))],2)
            e=max(2,round(rng.uniform(band-8,band-3)/math.log10(p)))
            f=max(2,round(rng.uniform(2,4.5)/math.log10(q)))
            power=p**e*q**f
            add(db,f"auto-{epoch:05}-round-{i:03}",prefix("round",filename,1.35,1301)+
                [RUN/"pools"/"coeff-radical.bin",power,p*q,rng.choice((1,2,3)),0,path.stat().st_size//20])
    gpu_pending=db.execute("SELECT count(*) FROM work WHERE kind='gpu' AND state IN ('pending','running')").fetchone()[0]
    if gpu_pending<3:
        seen=set()
        for job in db.execute("SELECT args FROM work WHERE kind='gpu' AND state<>'error'"):
            args=json.loads(job[0])
            for signature in args[4:]:
                seen.add((args[1],args[2],signature))
        squareful=RUN/"pools"/"squareful-lower.bin"
        powered_low=RUN/"pools"/"cross-power21.bin"
        powered_high=RUN/"pools"/"cross-power25.bin"
        for i in range(5):
            band=rng.choice(("21","21","25"))
            lo=RUN/"pools"/("cross-lo.bin" if band=="21" else "cross-mid.bin")
            hi=RUN/"pools"/f"cross-hi{band}.bin"
            if band=="21" and i%2==0 and squareful.exists():
                lo=squareful
            powered=i>=3 and powered_low.exists() and powered_high.exists()
            if powered:
                lo,hi=(squareful, powered_low) if i==3 and squareful.exists() else (powered_low,powered_high)
            minimum_modulus=5*10**8 if lo==squareful or powered else 10**7
            signatures=[]
            for attempt in range(14):
                p,q=rng.sample(PRIMES[:rng.choice((16,44,80))],2)
                mixed=(lo==squareful or powered) and attempt%2==0
                first_range,second_range=((5.5,9.0),(5.5,9.0)) if mixed else ((2.7,5.2),(2.1,4.8))
                e=max(2,round(rng.uniform(*first_range)/math.log10(p)))
                f=max(2,round(rng.uniform(*second_range)/math.log10(q)))
                first,second=p**e,q**f
                modulus=first*second
                maximum_modulus=2**64 if mixed and max(first,second)<2**32 else 2**32
                signature=f"{modulus}:{p*q}"
                configuration=(str(lo),str(hi),signature)
                if minimum_modulus<=modulus<maximum_modulus and configuration not in seen:
                    seen.add(configuration)
                    signatures.append(signature)
            if lo.exists() and hi.exists() and signatures:
                add(db,f"auto-{epoch:05}-gpu-{i:02}",["gpu",lo,hi,1.35,*signatures])
    if epoch%3==1:
        for i in range(36+8*families["mult-crt"]):
            bits=rng.choice((120,144,176,208,240))
            add(db,f"auto-{epoch:05}-mult-crt-{i:03}",
                ["mult-crt",rng.getrandbits(64),2400,rng.randrange(3),1.34,"--crt",
                 "--max-bits",bits,"--prime-cap",rng.choice((193,389,647,1301)),
                 "--mod-digits",rng.randint(13,min(38,bits//4))])
    if epoch%3==2:
        for i in range(48+8*families["padic-skew"]):
            n=rng.choice((2,3,3,3,4,5,7))
            lo,hi=rng.choice(((1,9),(9,21),(21,40),(40,64),(64,96)))
            cap=rng.choice((768,1392,2180,3570,5600,8200))
            prime=rng.choice(PRIMES[:rng.choice((12,30,80))])
            lower=int(10**max(3,38/n-1))
            skew=rng.choice((0.08,0.15,0.3,0.6,1.7,3.3,6.7,12.5))
            add(db,f"auto-{epoch:05}-padic-skew-{i:03}",prefix("padic-skew","none",1.34,1103)+
                [lo,hi,cap,prime,n,rng.choice((2,3,4)),lower,10**19,skew])
    if epoch%3==0:
        for i in range(52+8*families["padic-box"]):
            n=rng.choice((3,3,3,4,4,5,6,7,9))
            lo,hi=rng.choice(((1,17),(17,39),(39,65),(65,97),(97,143),(143,195)))
            cap=rng.choice((192,328,512,750,1100,1650))
            prime=rng.choice(PRIMES[:rng.choice((12,28,64))])
            maximum=10**rng.choice((22,22,23,24,25,27,29,31))
            density=rng.choice((48,96,192,384,768))
            add(db,f"auto-{epoch:05}-padic-box-{i:03}",prefix("padic-box","none",1.34,1103)+
                [lo,hi,cap,prime,n,maximum,density])
            if i%2==0:
                q=rng.choice([p for p in PRIMES[:36] if p!=prime])
                if i%8==0:
                    n=2
                    maximum=min(maximum,10**24)
                digits=max(3,2*math.log10(maximum)/n-math.log10(density))
                exponent=max(2,round(rng.uniform(.2,.55)*digits/math.log10(q)))
                add(db,f"auto-{epoch:05}-padic-box-crt-{i:03}",prefix("padic-box-crt","none",1.34,1103)+
                    [lo,hi,cap,prime,n,maximum,density,q,exponent])
    if epoch%4==2:
        for i in range(24+8*families["square-crt"]):
            pool_file=rng.choice(("surd.bin","surd.bin","surd.bin","squareful-lower.bin"))
            maximum=10**rng.choice((22,23,24,26,28,30,32,34))
            add(db,f"auto-{epoch:05}-square-crt-{i:03}",prefix("square-crt",pool_file,1.32,701)+
                [rng.getrandbits(64),360000,maximum,rng.choice((96,192,384))])
    if epoch%4==1 and (RUN/"pools"/"padic-coefficients.bin").exists():
        for i in range(32+8*families["padic-coeff"]):
            p=rng.choice(PRIMES[:rng.choice((14,32,64))])
            q=rng.choice([prime for prime in PRIMES[:32] if prime!=p]) if i%3 else 0
            n=rng.choice((2,3,3,3,4,4,5,6,7))
            maximum=10**rng.choice((22,23,24,25,26,28,30,33))
            density=rng.choice((96,192,384,768))
            exponent=rng.randint(2,10) if q else 0
            while q and p*q**exponent>=2**64:
                exponent-=1
            add(db,f"auto-{epoch:05}-padic-coeff-{i:03}",prefix("padic-coeff","padic-coefficients.bin",1.34,1103)+
                [rng.getrandbits(64),110000,p,n,maximum,density,q,exponent])
    if epoch%4==3 and (RUN/"pools"/"anchor-coefficients.bin").exists():
        for i in range(16+8*families["anchor-cross-batch-factor"]):
            mode="anchor-cross-batch" if i%4==0 else "anchor-cross-batch-factor"
            maximum=10**rng.choice((22,23,24,25,27,30,33))
            add(db,f"auto-{epoch:05}-anchor-batch-{i:02}",prefix(mode,"anchor-coefficients.bin",1.34,1103)+
                [rng.getrandbits(64),6,16,maximum])
    if epoch%4==0:
        from stage24 import add_random
        requested=48+8*families["mixed-padic"]+8*families["mixed-padic-factor"]
        add_random(db,rng,requested,f"auto-{epoch:05}-mixed-padic",1.34)
    if epoch%4==1:
        from stage25 import add_padic_cf,add_power_cf,add_random
        requested=48+8*families["padic-diagonal"]+8*families["padic-diagonal-factor"]
        add_random(db,rng,requested,f"auto-{epoch:05}-padic-diagonal")
        add_power_cf(db,rng,24+8*families["power-cf-factor"],f"auto-{epoch:05}-power-cf")
        add_padic_cf(db,rng,32+8*families["padic-cf-factor"],f"auto-{epoch:05}-padic-cf")
    if epoch%6==3:
        from stage26 import add_random
        requested=56+8*families["anchor-gap"]+8*families["anchor-gap-factor"]
        add_random(db,rng,requested,f"auto-{epoch:05}-anchor-gap")
        add_random(db,rng,24,f"auto-{epoch:05}-anchor-gap-exact",exact=True)
    if epoch%5==2:
        from stage27 import add_random
        requested=40+8*families["wide-padic"]+8*families["wide-padic-factor"]
        add_random(db,rng,requested,f"auto-{epoch:05}-wide-padic")
    if epoch%5==3:
        from stage28 import add_affine,add_two_adic
        requested=48+8*(families["mult-two"]+families["mult-two-crt"]+families["evolve-two"])
        add_two_adic(db,rng,requested,f"auto-{epoch:05}-two-adic")
        add_affine(db,rng,24+8*families["evolve-affine"],f"auto-{epoch:05}-affine")
    db.execute("INSERT INTO campaign(epoch,created) VALUES(?,datetime('now'))",(epoch,))
    db.commit()
    floor_pending=db.execute("""SELECT count(*) FROM work WHERE kind='mandatory-support'
                                 AND state IN ('pending','running')""").fetchone()[0]
    if floor_pending<150 and epoch%3==0:
        from radical_sets import add_targeted, add_wave
        if epoch%9==0:
            add_targeted(db,8)
            add_targeted(db,1,min_support=12,max_support=13,max_c=10**31)
        add_wave(db,epoch+1,24)
    if epoch%6==2 and db.execute("SELECT count(*) FROM work WHERE kind='exact-pair' AND state='pending'").fetchone()[0]<20:
        from exhaust import add_pair_neighborhood, add_pairs
        add_pairs(db,24)
        add_pair_neighborhood(db,epoch,96)
    if epoch%4==0:
        from variants import run
        near_misses=[v["triple"] for v in candidates if not v["in_catalogue"] and v["quality_lower_bound"]>=1.37]
        if near_misses:
            run(near_misses[:8],extra_radius=min(4,epoch//4+1))
    print(f"queued adaptive wave {epoch}, allocations informed by {dict(families)}",flush=True)

def run():
    db=connection()
    db.execute("CREATE TABLE IF NOT EXISTS campaign(epoch INTEGER PRIMARY KEY,created TEXT NOT NULL)")
    db.commit()
    while True:
        candidates=best(db)
        snapshot(db,candidates)
        if WINNER.exists():
            print(f"certificate verified and saved to {WINNER}",flush=True)
            return
        backlog=db.execute("""SELECT count(*) FROM work WHERE kind NOT IN ('gpu','exact-rect','exact-unit','exact-focus','exact-pair','exact-gap','fixed-support','mandatory-support')
                               AND state IN ('pending','running')""").fetchone()[0]
        if backlog<140:
            epoch=db.execute("SELECT coalesce(max(epoch),-1)+1 FROM campaign").fetchone()[0]
            extend(db,epoch,candidates)
        time.sleep(30)

if __name__=="__main__":
    run()
