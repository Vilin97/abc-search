"""Run the GPU queue alongside the CPU workers, with the same checkpoints."""
import json
import os
from pathlib import Path
import subprocess
import time

from runner import ROOT,RUN,STATUS,WINNER,check_output,connection

def service():
    db=connection()
    db.execute("UPDATE work SET state='pending' WHERE kind='gpu' AND state='running'")
    db.commit()
    while not WINNER.exists():
        db.execute("BEGIN IMMEDIATE")
        row=db.execute("SELECT * FROM work WHERE state='pending' AND kind='gpu' ORDER BY rowid LIMIT 1").fetchone()
        if row:
            db.execute("UPDATE work SET state='running', attempts=attempts+1 WHERE name=?",(row["name"],))
        db.commit()
        if not row:
            time.sleep(3)
            continue
        output=RUN/"candidates"/(row["name"]+".txt")
        temporary=output.with_suffix(".tmp")
        try:
            args=json.loads(row["args"])[1:]
            command=[str(ROOT/".venv/bin/python"),str(ROOT/"gpu_cross.py"),*args]
            with temporary.open("w") as log:
                result=subprocess.run(command,stdout=log,stderr=subprocess.PIPE,text=True,check=True)
            match=STATUS.search(result.stderr)
            if not match:
                raise ValueError(result.stderr)
            for line in result.stderr.splitlines():
                if "using CPU" in line:
                    print(line,flush=True)
            os.replace(temporary,output)
            check_output(output)
            db.execute("UPDATE work SET state='done',tested=?,reported=?,seconds=?,error=NULL WHERE name=?",
                       (*match.groups(),row["name"]))
        except Exception as error:
            state="pending" if row["attempts"]<2 else "error"
            db.execute("UPDATE work SET state=?,error=? WHERE name=?",(state,str(error),row["name"]))
        db.commit()

if __name__=="__main__":
    service()
