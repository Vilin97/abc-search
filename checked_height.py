"""Publish high-water marks for measured candidate heights."""

from datetime import datetime, timedelta, timezone
from html import escape
import json
from math import ceil, floor, log10
import os
from pathlib import Path
import re
import sqlite3
import subprocess

LABELS = {"cpu_audit": "minisforum2 audit", "gpu_check": "Americano GPU-assisted check"}


def add(series, kind, time, c):
    if kind not in LABELS or not isinstance(c, str) or not re.fullmatch("[1-9][0-9]{0,39}", c):
        return
    at = datetime.fromisoformat(time)
    if at.tzinfo is None:
        return
    stamp = at.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    samples = series.setdefault(kind, {})
    samples[stamp] = max(c, samples.get(stamp, "0"), key=int)


def cpu_audits(path):
    with sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=5) as db:
        # Keep first completed audit per candidate and preserve exact decimal order.
        return db.execute(
            "SELECT trials.stopped, reviews.c FROM reviews JOIN work USING(name)"
            " JOIN trials ON trials.name=work.name AND trials.attempt=work.attempts"
            " WHERE work.state='done' AND trials.stopped IS NOT NULL"
        ).fetchall()


def sample():
    series = {}
    try:
        previous = json.loads(Path("status.json").read_text()).get("checked_height", {})
        for kind, times in previous.items():
            for time, c in times.items():
                add(series, kind, time, c)
    except (OSError, ValueError, AttributeError, TypeError):
        pass
    if checkout := os.environ.get("ABC_HILLCLIMB_WORKSPACE"):
        try:
            for time, c in cpu_audits(Path(checkout) / "lower/runs/progress.sqlite3"):
                add(series, "cpu_audit", time, c)
        except (OSError, sqlite3.Error, ValueError):
            pass
    if helper := os.environ.get("ABC_AMERICANO_STATUS_HELPER"):
        try:
            raw = subprocess.check_output([helper, "heights"], text=True, timeout=25,
                                          stderr=subprocess.DEVNULL)
            if len(raw) <= 65_536:
                for row in json.loads(raw):
                    add(series, "gpu_check", row["time"], row["c"])
        except (OSError, ValueError, TypeError, KeyError, subprocess.SubprocessError):
            pass
    # Preserve only high-water changes. Each published snapshot retains the
    # time at which that height was first recorded.
    for kind, times in series.items():
        highest = 0
        series[kind] = {}
        for time, c in sorted(times.items()):
            if int(c) > highest:
                highest = int(c)
                series[kind][time] = c
    return series


def svg(series, updated):
    points = {kind: [(datetime.fromisoformat(time), int(c)) for time, c in sorted(times.items())]
              for kind, times in series.items() if times}
    values = [log10(c) for entries in points.values() for _, c in entries]
    now = datetime.strptime(updated, "%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=timezone.utc)
    start = min((entries[0][0] for entries in points.values()), default=now)
    finish = max(now, start + timedelta(hours=1))
    duration = finish - start
    end = finish + duration / 12
    lo = floor(min(values, default=0))
    hi = max(lo + 1, ceil(max(values, default=1)))

    def x(when):
        return 65 + 632 * ((when - start) / (end - start))

    def y(value):
        return 254 - 170 * (value - lo) / (hi - lo)

    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 744 324" role="img" aria-labelledby="title desc">',
        '<title id="title">Largest recorded c over time</title>',
        '<desc id="desc">Separate cumulative maxima for audited CPU candidates and instrumented GPU-assisted checks. The vertical scale is logarithmic.</desc>',
        '<style>.bg{fill:#fff}.ink{fill:#17233a}.muted{fill:#48576b}.grid{stroke:#dce5ef}'
        '.cpu_audit{stroke:#087598;fill:#087598}.gpu_check{stroke:#a34216;fill:#a34216}'
        '@media(prefers-color-scheme:dark){.bg{fill:#0e1726}.ink{fill:#eef4ff}.muted{fill:#b3c1d4}'
        '.grid{stroke:#334460}.cpu_audit{stroke:#72d8fa;fill:#72d8fa}'
        '.gpu_check{stroke:#ffb27e;fill:#ffb27e}}</style>',
        '<rect class="bg" width="744" height="324" rx="10"/>',
        '<g font-family="system-ui,sans-serif" font-size="13">',
        '<text class="ink" x="22" y="32" font-size="22" font-weight="600">Largest recorded c over time</text>',
        '<text class="muted" x="22" y="55">Candidate height on a log₁₀ scale</text>',
    ]
    for tick in range(lo, hi + 1, max(1, ceil((hi - lo) / 6))):
        a = y(tick)
        lines += [f'<line class="grid" x1="65" x2="697" y1="{a:.2f}" y2="{a:.2f}"/>',
                  f'<text class="muted" x="55" y="{a+4:.2f}" text-anchor="end">10^{tick}</text>']
    for i in range(5):
        when = start + duration * i / 4
        at = x(when)
        fmt = "%d %b %H:%M" if duration < timedelta(days=2) else "%d %b"
        lines += [f'<line class="grid" x1="{at:.2f}" x2="{at:.2f}" y1="84" y2="259"/>',
                  f'<text class="muted" x="{at:.2f}" y="279" text-anchor="middle">{when:{fmt}}</text>']
    for kind, entries in points.items():
        t, c = entries[0]
        path = f"M {x(t):.2f} {y(log10(c)):.2f}"
        for t, c in entries[1:]:
            path += f" H {x(t):.2f} V {y(log10(c)):.2f}"
        path += f" H {x(finish):.2f}"
        dash = ' stroke-dasharray="7 4"' if kind == "gpu_check" else ""
        lines.append(f'<path class="{kind}" d="{path}" style="fill:none" stroke-width="2.5"{dash}/>')
        for t, c in entries:
            lines.append(f'<circle class="{kind}" cx="{x(t):.2f}" cy="{y(log10(c)):.2f}" r="3">'
                         f'<title>{escape(LABELS[kind])} · {c} · {t:%d %b %H:%M UTC}</title></circle>')
    for kind, left in (("cpu_audit", 22), ("gpu_check", 280)):
        dash = ' stroke-dasharray="7 4"' if kind == "gpu_check" else ""
        lines += [f'<line class="{kind}" x1="{left}" x2="{left+21}" y1="305" y2="305" stroke-width="2.5"{dash}/>',
                  f'<text class="ink" x="{left+29}" y="309">{LABELS[kind]}</text>']
    lines += ['<text class="muted" x="695" y="309" text-anchor="end">UTC</text>', "</g>", "</svg>"]
    return "\n".join(lines) + "\n"


def markdown(series):
    lines = ["", "## Largest recorded candidate height", "",
             "![Largest c recorded over time](checked-height.svg)", "",
             "| Measurement | Largest c recorded |", "|---|---:|"]
    highest = 0
    for kind, label in LABELS.items():
        values = series.get(kind, {}).values()
        best = max(map(int, values), default=0)
        highest = max(highest, best)
        lines.append(f"| {label} | {f'`{best}`' if best else 'No measurements yet'} |")
    if highest:
        lines.append(f"| **Overall recorded maximum** | **`{highest}`** |")
    return lines + ["", "The CPU trace covers independently audited reports. The GPU trace starts "
                    "when height logging was enabled and covers primitive candidates entering the exact "
                    "host-side radical check after a GPU residue match. The plots do not use configured "
                    "ceilings, and a checked height does not imply a qualifying triple."]
