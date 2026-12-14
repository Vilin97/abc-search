"""Factor reported near misses exactly and retry qualifying certificates."""
from decimal import Decimal, localcontext
import json
from math import gcd,prod
import time
from sympy import factorint

from runner import FLOOR, RUN, WINNER, catalogue_triples, connection
from verify import publish

def scan():
    progress=RUN/"progress.json"
    if not progress.exists():
        return
    db=connection()
    db.execute("""CREATE TABLE IF NOT EXISTS audit (
        key TEXT PRIMARY KEY, a TEXT, b TEXT, c TEXT, radical TEXT, quality TEXT,
        a_factors TEXT, b_factors TEXT, c_factors TEXT, source TEXT, in_catalogue INTEGER)""")
    known=catalogue_triples()
    db.execute("CREATE TABLE IF NOT EXISTS audited_shards (name TEXT PRIMARY KEY)")
    pending=db.execute("""SELECT name FROM work WHERE state='done' AND reported>0
                          AND name NOT IN (SELECT name FROM audited_shards)
                          ORDER BY rowid LIMIT 400""").fetchall()
    for shard in pending:
        name=shard["name"]
        file=RUN/"candidates"/(name+".txt")
        candidates=[]
        for line in file.read_text().splitlines():
            a,b,c=map(int,line.split()[:3])
            candidates.append({"triple":[a,b,c],"checkpoint":name,"in_catalogue":(a,b,c) in known})
        for candidate in candidates:
            factor_candidate(db,candidate)
        db.execute("INSERT OR IGNORE INTO audited_shards VALUES (?)",(name,))
        db.commit()
    export(db)

def factor_candidate(db,candidate):
    a,b,c=candidate["triple"]
    key=" ".join(map(str,(a,b,c)))
    if db.execute("SELECT 1 FROM audit WHERE key=?",(key,)).fetchone():
        return
    if a+b!=c or not (0<a<=b and c>FLOOR) or gcd(a,b)!=1:
        print(f"rejected inconsistent checkpoint {candidate['checkpoint']}",flush=True)
        return
    factors=[sorted((int(p),int(e)) for p,e in factorint(n).items()) for n in (a,b,c)]
    if any(prod(p**e for p,e in f)!=n for n,f in zip((a,b,c),factors,strict=True)):
        raise ValueError(f"factorization product mismatch: {key}")
    radical=prod(p for f in factors for p,_ in f)
    with localcontext() as context:
        context.prec=60
        quality=str(Decimal(c).ln()/Decimal(radical).ln())
    if c*c>radical**3:
        destination=RUN/f"published-qualifier-{c}.json" if candidate["in_catalogue"] else WINNER
        publish(a,b,c,candidate["checkpoint"],destination)
        print(f"certificate verified and saved to {destination}",flush=True)
    db.execute("INSERT OR IGNORE INTO audit VALUES (?,?,?,?,?,?,?,?,?,?,?)",
               (key,str(a),str(b),str(c),str(radical),quality,*map(json.dumps,factors),
                candidate["checkpoint"],int(candidate["in_catalogue"])))
    db.commit()

def export(db):
    state=[]
    for row in db.execute("""SELECT * FROM audit ORDER BY CAST(quality AS REAL) DESC LIMIT 20"""):
        state.append({"triple":[int(row[k]) for k in ("a","b","c")],
                      "radical":int(row["radical"]),"quality":row["quality"],
                      "factorizations":[json.loads(row[k]) for k in ("a_factors","b_factors","c_factors")],
                      "source":row["source"],"in_catalogue":bool(row["in_catalogue"])})
    temporary=RUN/"verified-candidates.tmp"
    temporary.write_text(json.dumps(state,indent=2)+"\n")
    temporary.replace(RUN/"verified-candidates.json")

if __name__=="__main__":
    while not WINNER.exists():
        scan()
        time.sleep(30)
