"""Read aggregate progress without publishing worker paths or raw artifacts."""

import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
from urllib.request import urlopen

CONTEST = "https://github.com/Vilin97/abc-hillclimb"
STATES = ("done", "running", "pending", "error")


def service_state(unit):
    try:
        state = subprocess.run(
            ["systemctl", "--user", "is-active", unit],
            capture_output=True, text=True, timeout=3
        ).stdout.strip()
    except (OSError, subprocess.TimeoutExpired):
        return "unknown"
    return state if state in ("active", "inactive", "activating", "deactivating", "failed") else "unknown"


def counts(rows):
    shards = dict.fromkeys(STATES, 0)
    checks = 0
    for state, size, tested in rows:
        if (state not in shards or type(size) is not int or type(tested) is not int
                or not 0 <= size < 10**12 or not 0 <= tested < 10**30):
            raise ValueError("Invalid worker counts")
        shards[state] = size
        if state == "done":
            checks = tested
    return {"shards": shards, "tests": checks}


def worker_counts(path):
    with sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=4) as db:
        return counts(db.execute(
            "SELECT state, count(*), coalesce(sum(tested), 0) FROM work GROUP BY state"
        ))


def replay_upper(directories):
    best = None
    for directory in directories:
        for path in directory.glob("T4_*.log"):
            match = re.fullmatch(r"T4_([1-9][0-9]{0,11})", path.stem)
            if not match or path.stat().st_size > 256_000:
                continue
            seed = int(match[1])
            proposition = f"Hillclimb.IsUpperBound (Hillclimb.tower 4 {seed})"
            challenge = path.with_name(path.stem + ".challenge.lean").read_text().splitlines()
            log = path.read_text()
            if (f"theorem hillclimb_upper : {proposition} := by sorry" in challenge
                    and "con-leche: theorem hillclimb_upper justified by the solution" in log.splitlines()
                    and "(--verified)" in log
                    and log.rstrip().endswith("Verified: " + proposition)):
                best = seed if best is None else min(best, seed)
    return best


def public_bracket():
    url = "https://raw.githubusercontent.com/Vilin97/abc-hillclimb/main/history.json"
    with urlopen(url, timeout=7) as response:
        ledger = json.loads(response.read(2_000_000))
    bounds = {}
    for row in ledger["records"]:
        side, value = row["side"], row["value"]
        if side not in ("lower", "upper"):
            continue
        if isinstance(value, dict):
            height, seed = value["height"], value["seed"]
            if (type(height) is not int or not 0 <= height <= 64
                    or not re.fullmatch(r"[1-9][0-9]{0,999}", seed)):
                raise ValueError("Invalid tower")
            value = f"tow_{height}({seed})"
        elif not re.fullmatch(r"[1-9][0-9]{0,999}", value):
            raise ValueError("Invalid bound")
        bounds[side] = value
    return bounds


def snapshot():
    checkout = os.environ.get("ABC_HILLCLIMB_WORKSPACE")
    if not checkout:
        return None
    root = Path(checkout)
    data = {"services": {side: service_state(f"abc-hillclimb-astra@{side}.service")
                         for side in ("lower", "upper")}}
    try:
        data["public_bounds"] = public_bracket()
    except (OSError, ValueError, KeyError, TypeError):
        pass
    try:
        data["minisforum2_search"] = worker_counts(root / "lower/runs/progress.sqlite3")
    except (OSError, ValueError, sqlite3.Error):
        pass
    try:
        seed = replay_upper([root / "upper/certificates", root / "upper/research/certificates"])
        if seed is not None:
            data["local_replay_upper_seed"] = seed
    except (OSError, ValueError):
        pass
    for variable, key in (("ABC_AZURE_STATUS_HELPER", "azure_search"),
                          ("ABC_AMERICANO_STATUS_HELPER", "americano_gpu_search")):
        helper = os.environ.get(variable)
        if not helper:
            continue
        try:
            raw = subprocess.check_output([helper], text=True, timeout=25, stderr=subprocess.DEVNULL)
            if len(raw) <= 4096:
                data[key] = counts(json.loads(raw))
        except (OSError, ValueError, TypeError, subprocess.SubprocessError):
            pass
    return data


def markdown(data):
    if data is None:
        return []
    lines = ["", "## Hillclimb progress", "", f"[Competition standings]({CONTEST}#standings)", ""]
    bounds = data.get("public_bounds", {})
    if "lower" in bounds and "upper" in bounds:
        lines += [f"**Accepted bracket** · `{bounds['lower']} ≤ B(0.5) ≤ {bounds['upper']}`", ""]
    else:
        lines += ["The contest bracket could not be refreshed for this snapshot.", ""]
    lines += [f"GPT-6.3 Astra on minisforum2 · lower bound **{data['services']['lower']}**"
              f" · upper bound **{data['services']['upper']}**.", "",
              "| Search | Completed shards | Checks | Running | Queued | Errors |",
              "|---|---:|---:|---:|---:|---:|"]
    for key, name in (("minisforum2_search", "minisforum2"), ("azure_search", "Azure"),
                      ("americano_gpu_search", "Americano GPUs")):
        stats = data.get(key)
        if stats is None:
            lines.append(f"| {name} | unavailable | — | — | — | — |")
            continue
        shards = stats["shards"]
        lines.append(f"| {name} | {shards['done']:,} | {stats['tests']:,} | "
                     f"{shards['running']:,} | {shards['pending']:,} | {shards['error']:,} |")
    lines += ["", "Individual checks can overlap across methods.", ""]
    if "local_replay_upper_seed" in data:
        seed = data["local_replay_upper_seed"]
        lines.append(f"The best logged local tower-4 replay is `tow_4({seed})`."
                     " The accepted bracket is tracked separately above.")
    return lines
