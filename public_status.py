"""Export only aggregate counters from one consistent SQLite snapshot."""
from datetime import datetime, timezone
from pathlib import Path
import json
import sqlite3
import subprocess
import re
from verify import BOUND,verify
import checked_height
import hillclimb_status

def snapshot():
    db=sqlite3.connect("file:runs/progress.sqlite3?mode=ro",uri=True,timeout=60)
    db.execute("BEGIN")
    stamp=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    counts={k:0 for k in ("done","running","pending","error")}
    methods={}
    for name,state,num,tested in db.execute(
        "SELECT kind,state,count(*),sum(tested) FROM work GROUP BY kind,state"):
        if state not in counts or not re.fullmatch("[a-z0-9_-]+",name):
            raise ValueError("Unknown method or state")
        counts[state]+=num
        if state=="done":
            methods[name]=dict(shards=num,tests=tested or 0)
    audited,best=db.execute("select count(*),max(cast(quality as real)) from audit").fetchone()
    db.close()
    services={}
    for name in ("search","campaign","audit","exhaust","gpu","splitunits"):
        result=subprocess.run(["systemctl","--user","is-active","abc-"+name],capture_output=True,text=True)
        services[name]=result.stdout.strip() if result.stdout.strip() in {
            "active","inactive","activating","deactivating","failed"} else "unknown"
    outcome="No qualifying certificate recorded."
    path=Path("runs/certificate.json")
    if path.is_file():
        try:
            verify(json.loads(path.read_text()))
            outcome="A certificate passed the arithmetic checks. Novelty requires separate review."
        except Exception:
            outcome="Certificate file present. Verification failed."
    return dict(updated=stamp,cutoff=str(BOUND),outcome=outcome,shards=counts,
                tests=sum(m['tests'] for m in methods.values()),audited=audited,
                best_quality=best,services=services,methods=methods,
                hillclimb=hillclimb_status.snapshot(),checked_height=checked_height.sample())

def write():
    s=snapshot()
    lines=["# Search status","",s['updated']+" · [Machine-readable snapshot](status.json)","",
           "**"+s['outcome']+"**","",
           "| Measure | Count |","|---|---:|"]
    for key,value in s['shards'].items():
        lines.append(f"| Shards · {key} | {value:,} |")
    lines.extend([f"| Tests in completed shards | {s['tests']:,} |",
                  f"| Distinct audited triples | {s['audited']:,} |",""])
    if s['best_quality'] is not None:
        lines.append(f"Highest audited quality, including catalogue entries, is **{s['best_quality']:.12f}**. The target is strictly above 1.5.")
    lines.extend(hillclimb_status.markdown(s["hillclimb"]))
    lines.extend(checked_height.markdown(s["checked_height"]))
    lines.extend(["","## Workers","", "| Service | State |","|---|---|"])
    for name,state in s['services'].items():
        lines.append(f"| abc-{name} | {state} |")
    lines.extend(["","## Completed work by method","",
                  "Methods count tests differently and can overlap. These figures do not measure unique triples or exhaustive coverage.","",
                  "| Method | Shards | Tests |","|---|---:|---:|"])
    for name,m in sorted(s['methods'].items(),key=lambda item:-item[1]['tests']):
        lines.append(f"| {name} | {m['shards']:,} | {m['tests']:,} |")
    Path("STATUS.md").write_text("\n".join(lines)+"\n")
    Path("status.json").write_text(json.dumps(s,indent=2)+"\n")
    Path("checked-height.svg").write_text(checked_height.svg(s["checked_height"], s["updated"]))

if __name__=="__main__":
    write()
