"""Resumable worker pool for abc experiments."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import threading
import time

ROOT = Path(__file__).resolve().parent
RUN = ROOT / "runs"
FLOOR = 613474845886230468750
STATUS = re.compile(r"tested (\d+) reported (\d+) seconds ([\d.e+-]+)")
WINNER = RUN / "certificate.json"
BUILD = ROOT / "search"
PYTHON_SEARCHES={"mult":"multiplicative.py","mult-crt":"multiplicative.py","evolve":"evolve.py","elliptic":"elliptic.py",
                 "real-unit":"real_units.py","algebraic-cf":"algebraic_cf.py","projection":"quadratic_projection.py"}
WRITE = threading.Lock()

def connection():
    db = sqlite3.connect(RUN/"progress.sqlite3", timeout=30)
    db.row_factory = sqlite3.Row
    db.execute("PRAGMA busy_timeout=30000")
    db.execute("PRAGMA journal_mode=WAL")
    db.execute("""CREATE TABLE IF NOT EXISTS work (name TEXT PRIMARY KEY, kind TEXT, args TEXT,
        state TEXT DEFAULT 'pending', attempts INTEGER DEFAULT 0, tested INTEGER, reported INTEGER,
        seconds REAL, error TEXT)""")
    db.execute("CREATE INDEX IF NOT EXISTS work_state_kind ON work(state,kind)")
    db.execute("CREATE INDEX IF NOT EXISTS work_args ON work(args)")
    return db

def add(db, name, args, kind=None):
    encoded=json.dumps(list(map(str,args)))
    db.execute("""INSERT OR IGNORE INTO work(name,kind,args)
        SELECT ?,?,? WHERE NOT EXISTS (SELECT 1 FROM work WHERE args=? AND state<>'error')""",
        (name,kind or args[0],encoded,encoded))

def prefix(mode, name, quality=1.32, cap=101):
    return [mode, str(RUN/"pools"/name), FLOOR, quality, cap]

@lru_cache(maxsize=40)
def trial_primes(maximum):
    return [p for p in range(2, maximum+1) if all(p % x for x in range(2,math.isqrt(p)+1))]

def prime_powers(p, minimum, maximum):
    value = p*p
    while value <= maximum:
        if value >= minimum:
            yield value
        value *= p

def bootstrap(db):
    source = "simple.bin"
    size = (RUN/"pools"/source).stat().st_size // 20
    # Prime power collisions complement the close-pair search, which includes
    # every term in the pool regardless of the gap between adjacent terms.
    for i in range(0,size,40000):
        add(db, f"simple-near-{i:09}", prefix("near",source,1.32,503)+[i,i+40000,64])
    ps = trial_primes(600)
    for p in ps:
        for m in prime_powers(p, 10**9, 10**16):
            add(db,f"simple-pure-{m:018}",prefix("mod", source,1.32,389)+[m,p])
    # Products of two prime powers let the third term carry a distributed
    # repeated-prime contribution that escapes a single large-modulus pass.
    for i,p in enumerate(ps[:7]):
        for q in ps[i+1:15]:
            pp = list(prime_powers(p,1000,10**12))
            qq = list(prime_powers(q,1000,10**12))
            prospective = ((m*n, m, n) for m in pp for n in qq if 10**10 <= m*n <= 10**13)
            ranked = sorted(prospective,key=lambda t:abs(math.log(t[1]/t[2]))+.1*abs(math.log10(t[0])-11))
            for modulus, _, _ in ranked[:8]:
                add(db,f"simple-product-{modulus:018}",prefix("mod",source,1.32,389)+[modulus,p*q])
    db.commit()

@lru_cache(maxsize=1)
def catalogue_triples():
    known=set()
    for filename,columns in (("high-quality.txt",slice(0,3)),
                             ("de-weger-gain-specialcases.txt",slice(-3,None))):
        source=ROOT/"sources"/filename
        if source.exists():
            known.update(tuple(map(int,line.split()[columns])) for line in source.read_text().splitlines() if line.strip())
    return frozenset(known)

def check_output(path):
    with path.open() as lines:
        for line in lines:
            parts = line.split()
            if len(parts) != 6:
                continue
            a,b,c,r = map(int,parts[:4])
            if c > FLOOR and a+b == c and math.gcd(a,b) == 1 and c*c > r**3:
                from verify import publish
                destination=RUN/f"published-qualifier-{c}.json" if (a,b,c) in catalogue_triples() else WINNER
                with WRITE:
                    if not destination.exists():
                        publish(a,b,c,path,destination)

def worker(preferred):
    db = connection()
    while not WINNER.exists():
        with WRITE:
            db.execute("BEGIN IMMEDIATE")
            job = db.execute("""SELECT * FROM work WHERE state='pending' AND kind=?
                                 ORDER BY rowid LIMIT 1""",(preferred,)).fetchone()
            if not job:
                running={r[0]:r[1] for r in db.execute(
                    "SELECT kind,count(*) FROM work WHERE state='running' GROUP BY kind")}
                priority={"padic":4,"cross":4,"cross-factor":4,"fold":4,"near":3,
                          "round":3,"surd":3,"variants":3,"exact-small":3,"line":3,
                          "mixlat":2,"mult":2,"evolve":2,"crt":2,"constrained":2,
                          "lift":1,"lambda":1,"belyi":1,"elliptic":1,"norm":1,"sunit":1,
                          "mixed":1,"cubic":1,"lat":1,"pair":1,"mod":1,"dual":2,"cf":1,
                          "liftfold":3,"liftfold-signed":3,"real-unit":4,"powers":3,"structured":4,"algebraic-cf":3,
                          "rootcol":4,"rootcol-factor":4,"exact-rect":1,"exact-unit":1,"fixed-support":2}
                ready={r[0] for r in db.execute(
                    "SELECT DISTINCT kind FROM work WHERE state='pending' AND kind!='gpu'")}
                methods=sorted(ready,key=lambda kind:(running.get(kind,0)/priority.get(kind,2),-priority.get(kind,2),kind))
                for kind in methods:
                    job=db.execute("""SELECT * FROM work WHERE state='pending' AND kind=?
                                     ORDER BY rowid LIMIT 1""",(kind,)).fetchone()
                    if job:
                        break
                else:
                    job=db.execute("SELECT * FROM work WHERE state='pending' AND kind!='gpu' ORDER BY rowid LIMIT 1").fetchone()
            if job:
                db.execute("UPDATE work SET state='running', attempts=attempts+1 WHERE name=?", (job["name"],))
            db.commit()
        if not job:
            time.sleep(2)
            continue
        name = job["name"]
        output = RUN/"candidates"/(name+".txt")
        temporary = output.with_suffix(".tmp")
        try:
            args=list(map(str,json.loads(job["args"])))
            command=[str(BUILD),*args]
            if script:=PYTHON_SEARCHES.get(args[0]):
                command=[str(ROOT/".venv/bin/python"),str(ROOT/script),*args[1:]]
            with temporary.open("w") as log:
                result = subprocess.run(command,cwd=ROOT,stdout=log,stderr=subprocess.PIPE,text=True)
            if result.returncode:
                raise RuntimeError(result.stderr.strip())
            os.replace(temporary,output)
            check_output(output)
            match = STATUS.search(result.stderr)
            if not match:
                raise ValueError("missing statistics: "+result.stderr)
            db.execute("UPDATE work SET state='done',tested=?,reported=?,seconds=?,error=NULL WHERE name=?",
                       (*match.groups(),name))
        except Exception as error:
            state = "pending" if job["attempts"] < 2 else "error"
            db.execute("UPDATE work SET state=?,error=? WHERE name=?", (state,str(error),name))
        db.commit()

def status():
    db = connection()
    for row in db.execute("""SELECT kind,state,count(*) AS jobs,coalesce(sum(tested),0) AS tested,
        coalesce(sum(reported),0) AS reported, round(coalesce(sum(seconds),0),1) AS worker_seconds
        FROM work GROUP BY kind,state"""):
        print(dict(row))
    for row in db.execute("SELECT name,error FROM work WHERE state='error' LIMIT 10"):
        print(dict(row))

def service(workers):
    db = connection()
    db.execute("UPDATE work SET state='pending' WHERE state='running' AND kind!='gpu'")
    db.commit()
    while not WINNER.exists():
        preferred=("cross","line","line","fold","mult","near","cross","padic",
                   "cross","line","evolve","dual","cross","padic","crt","belyi",
                   "cubic","line","real-unit","padic","real-unit","constrained","variants","exact-rect",
                   "evolve","round","exact-unit","real-unit")
        with ThreadPoolExecutor(max_workers=workers) as executor:
            jobs=[executor.submit(worker,preferred[i%len(preferred)]) for i in range(workers)]
            for job in jobs:
                job.result()
        if WINNER.exists():
            break
        time.sleep(10)

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action",choices=["init","service","status"])
    parser.add_argument("--workers",type=int,default=16)
    args = parser.parse_args()
    (RUN/"candidates").mkdir(parents=True,exist_ok=True)
    if args.action == "init":
        bootstrap(connection())
    elif args.action == "service":
        service(args.workers)
    else:
        status()
