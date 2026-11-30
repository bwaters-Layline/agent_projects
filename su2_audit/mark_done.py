#!/usr/bin/env python3
"""Tick off a roadmap item: mark it in its area file, the master backlog and the progress log.

    python mark_done.py ID "status text" [--date YYYY-MM-DD]

Example:
    python mark_done.py MSH-064 "Done in PR #183 (docs/stale-io-dev-pages)"
"""
import argparse
import datetime
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("id")
    parser.add_argument("status")
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    args = parser.parse_args()
    item = args.id
    line = f"- **Status:** ✅ {args.date}: {args.status}"

    # Area file: a status line right under the heading.
    anchor = f'<a id="{item}"></a>'
    for area in sorted(HERE.glob("0*.md")):
        text = area.read_text(encoding="utf-8")
        if anchor not in text:
            continue
        lines = text.split("\n")
        start = next(i for i, l in enumerate(lines) if l == anchor)
        heading = next(i for i in range(start, len(lines)) if lines[i].startswith("### "))
        if not lines[heading].startswith(f"### ✅ "):
            lines[heading] = lines[heading].replace("### ", "### ✅ ", 1)
        if lines[heading + 1].startswith("- **Status:**"):
            lines[heading + 1] = line
        else:
            lines.insert(heading + 1, line)
        area.write_text("\n".join(lines), encoding="utf-8", newline="\n")
        break
    else:
        print(f"no item {item}", file=sys.stderr)
        return 1

    # README: tick the master-backlog and quick-win rows, and log it.
    readme = HERE / "README.md"
    text = readme.read_text(encoding="utf-8")
    row = re.compile(r"^(\| \[" + re.escape(item) + r"\]\([^)]*\) \| )(?!✅ )", re.M)
    text = row.sub(r"\1✅ ", text)
    log_head = "## Progress log\n"
    entry = f"| {args.date} | [{item}]({area.name}#{item}) | {args.status} |"
    if log_head not in text:
        marker = "\n---\n\n## 1. Executive summary"
        block = (f"\n---\n\n{log_head}\nItems ticked off so far. A done item is marked ✅ in the master backlog "
                 "and in its area file, with a status line under its heading. Tick one off with "
                 "`python mark_done.py ID \"status\"`.\n\n| Date | Item | Status |\n|---|---|---|\n")
        text = text.replace(marker, block + entry + "\n" + marker, 1)
    else:
        start = text.index(log_head)
        end = text.index("\n\n", text.index("|---|---|---|", start))
        log = text[start:end]
        if f"[{item}]" in log:
            log = re.sub(r"^\| [^|]* \| \[" + re.escape(item) + r"\][^\n]*$", entry, log, flags=re.M)
        else:
            log += "\n" + entry
        text = text[:start] + log + text[end:]
    readme.write_text(text, encoding="utf-8", newline="\n")

    # backlog.json
    data_path = HERE / "backlog.json"
    data = json.loads(data_path.read_text(encoding="utf-8"))
    for entry_json in data:
        if entry_json["id"] == item:
            entry_json["status"] = f"done {args.date}: {args.status}"
    data_path.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"{item} ticked off in {area.name}, README.md and backlog.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
