import time
from splitunits import wave
from runner import connection,WINNER,RUN
db=connection()
db.execute("CREATE TABLE IF NOT EXISTS splitunits_epoch(k integer primary key)")
db.commit()
while not WINNER.exists():
    if db.execute("select count(*) from work where state in ('running','pending') and name glob 'splitunits-*'").fetchone()[0]>120:
        time.sleep(45)
        continue
    if db.execute("select 1 from work where state='error' and name glob 'splitunits-*' limit 1").fetchone():
        print("Holding additional batches for worker error review")
        time.sleep(300)
        continue
    k=db.execute("select coalesce(max(k),2)+1 from splitunits_epoch").fetchone()[0]
    wave(k)
    db.execute("insert or ignore into splitunits_epoch values (?)",(k,))
    db.commit()
    # Retain pools referenced by checkpoints, limit total disk growth.
    if k>=250:
        break
    time.sleep(180)
