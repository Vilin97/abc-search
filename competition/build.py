"""Validate the record sequence and regenerate the public standings and chart."""

from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from html import escape
import json
from math import log2
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Bound:
    height: int
    seed: int

    @classmethod
    def parse(cls, value):
        height, digits = (0, value) if isinstance(value, str) else (
            value["height"], value["seed"]
        )
        if type(height) is not int or height < 0 or not re.fullmatch("[1-9][0-9]*", digits):
            raise ValueError("Use a positive integer or a nonnegative tower height and positive seed")
        return cls(height, int(digits))

    def label(self):
        return f"tow_{self.height}({self.seed})" if self.height else str(self.seed)

    def scale(self):
        # Adding one tower level adds one unit on the iterated-log scale.
        steps, value = self.height, self.seed
        while value >= 2:
            value = log2(value)
            steps += 1
        return steps + log2(value)


def compare(left, right):
    """Compare two towers exactly without expanding either tower."""
    shared = min(left.height, right.height)
    lh, rh = left.height - shared, right.height - shared
    if lh == rh == 0:
        return (left.seed > right.seed) - (left.seed < right.seed)
    if rh:
        return -compare(right, left)
    floor_log = right.seed.bit_length() - 1
    if floor_log == 0:
        return 1
    order = compare(Bound(lh - 1, left.seed), Bound(0, floor_log))
    if order == 0 and right.seed.bit_count() != 1:
        return -1
    return order


def utc(text):
    if not re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", text):
        raise ValueError("Use ISO 8601 timestamps in UTC")
    return datetime.fromisoformat(text[:-1]).replace(tzinfo=timezone.utc)


def standings(ledger):
    current, history = {}, []
    end = utc(ledger["as_of"])
    for row in ledger["records"]:
        when, side, value = utc(row["time"]), row["side"], Bound.parse(row["value"])
        if side not in ("lower", "upper") or not row["credit"] or not row["evidence"]:
            raise ValueError("Each entry needs a side, credit and evidence")
        if side == "lower" and value.height:
            raise ValueError("A lower bound must be the exact c of a verified triple")
        if when > end or (history and when < history[-1][0]):
            raise ValueError("Record times must be ordered and at or before as_of")
        if side in current and compare(value, current[side]) != (1 if side == "lower" else -1):
            raise ValueError(f"Entry does not improve the {side} bound")
        current[side] = value
        if len(current) == 2 and compare(current["lower"], current["upper"]) > 0:
            raise ValueError("Lower bound exceeds upper bound")
        history.append((when, side, value, row))
    if len(current) != 2 or history[0][0] != history[1][0]:
        raise ValueError("Start with a common baseline for both bounds")
    return end, history, current


def chart(end, history):
    start = history[0][0]
    if end == start:
        end = start + timedelta(seconds=1)
    values = [value.scale() for _, _, value, _ in history]
    lo, hi = int(min(values)), int(max(values)) + 1
    axis_left, axis_right, axis_top, axis_bottom = 58, 650, 66, 284

    def x(when):
        return axis_left + (axis_right - axis_left) * (when - start) / (end - start)

    def y(value):
        return axis_bottom - (axis_bottom - axis_top) * (value - lo) / (hi - lo)

    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 780 352" role="img" '
        'aria-labelledby="title desc">',
        '<title id="title">Bounds on B(0.5) over time</title>',
        '<desc id="desc">Step chart of verified lower and upper bounds on a shared '
        'iterated base-two logarithm scale. Exact values and dated evidence are in the standings.</desc>',
        '<style>.surface{fill:#fff}.ink{fill:#18263a}.muted{fill:#48576d}.grid{stroke:#dbe3ed}'
        '.upper{stroke:#994816;fill:#994816}.lower{stroke:#126888;fill:#126888}'
        '@media(prefers-color-scheme:dark){.surface{fill:#111a27}.ink{fill:#eff4ff}'
        '.muted{fill:#afbed1}.grid{stroke:#324358}.upper{stroke:#ffb878;fill:#ffb878}'
        '.lower{stroke:#80d9f4;fill:#80d9f4}}</style>',
        '<rect class="surface" width="780" height="352" rx="10"/>',
        '<g font-family="system-ui, sans-serif" font-size="14">',
        '<text x="25" y="32" class="ink" font-size="21" font-weight="600">Bounds on B(0.5)</text>',
        '<text x="25" y="54" class="muted">Iterated log₂ scale</text>',
    ]
    for tick in range(lo, hi + 1, max(1, (hi - lo + 5) // 6)):
        pos = y(tick)
        out.append(f'<line class="grid" x1="{axis_left}" y1="{pos:.2f}" '
                   f'x2="{axis_right}" y2="{pos:.2f}"/>')
        out.append(f'<text class="muted" x="46" y="{pos + 5:.2f}" text-anchor="end">{tick}</text>')
    days = (end - start).total_seconds() / 86400
    date_format = "%d %b %H:%M" if days < 2 else "%d %b" if days < 300 else "%b %Y"
    for i in range(5):
        when = start + (end - start) * i / 4
        pos = x(when)
        out.append(f'<line class="grid" x1="{pos:.2f}" y1="{axis_top}" '
                   f'x2="{pos:.2f}" y2="{axis_bottom + 5}"/>')
        out.append(f'<text class="muted" text-anchor="middle" x="{pos:.2f}" y="311">'
                   f'{when:{date_format}}</text>')
    out.append('<text x="354" y="338" class="muted" text-anchor="middle">Time (UTC)</text>')
    endpoints = []
    for side in ("upper", "lower"):
        points = [(x(when), y(value.scale()), value) for when, name, value, _ in history
                  if name == side]
        path = f"M {points[0][0]:.2f} {points[0][1]:.2f}"
        for pos_x, pos_y, _ in points[1:]:
            path += f" H {pos_x:.2f} V {pos_y:.2f}"
        path += f" H {axis_right}"
        out.append(f'<path class="{side}" d="{path}" style="fill:none" '
                   f'stroke-width="3" stroke-dasharray="{"8 5" if side == "upper" else "none"}"/>')
        for pos_x, pos_y, value in points:
            out.append(f'<circle class="{side}" cx="{pos_x:.2f}" cy="{pos_y:.2f}" r="4">'
                       f'<title>{side.title()} bound {escape(value.label())}</title></circle>')
        endpoints.append((side, points[-1][1]))
    upper_y, lower_y = (pos for _, pos in endpoints)
    label_offset = 11 if lower_y - upper_y < 19 else 0
    for (side, pos), offset in zip(endpoints, (-label_offset, label_offset)):
        out.append(f'<text class="ink" x="664" y="{pos + offset + 5:.2f}">{side.title()} bound</text>')
    out.extend(("</g>", "</svg>"))
    return "\n".join(out) + "\n"


def table(end, history, current):
    lower, upper = (current[key].label() for key in ("lower", "upper"))
    lines = [
        "# Standings for B(0.5)", "",
        f"**Current bracket** · `{lower} ≤ B(0.5) ≤ {upper}`", "",
        f"**Exact gap ratio U/L** · `{upper} / {lower}`", "",
        f"Updated {end:%d %B %Y at %H:%M UTC}. [Competition rules](README.md)", "",
        "![Lower and upper bounds over time on a shared iterated-log scale](bounds.svg)", "",
        "| Accepted (UTC) | Side | New bound | Credit | Evidence |",
        "| --- | --- | --- | --- | --- |",
    ]
    for when, side, value, row in reversed(history):
        lines.append(f"| {when:%Y-%m-%d %H:%M:%S} | {side.title()} | `{value.label()}` | "
                     f"{row['credit']} | [Review]({row['evidence']}) |")
    return "\n".join(lines) + "\n"


def main():
    end, history, current = standings(json.loads((ROOT / "history.json").read_text()))
    output = {"bounds.svg": chart(end, history), "standings.md": table(end, history, current)}
    for filename, data in output.items():
        path = ROOT / filename
        if "--check" in sys.argv:
            if path.read_text() != data:
                raise SystemExit(f"{filename} is stale. Run python3 competition/build.py.")
        else:
            path.write_text(data)


if __name__ == "__main__":
    main()
