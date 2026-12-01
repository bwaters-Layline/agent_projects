#!/usr/bin/env python3
"""Tick off a roadmap item: mark it in its area file, the master backlog and the progress log.

    python mark_done.py ID "status text" [--date YYYY-MM-DD] [--partial]

`--partial` marks the item 🟡 (partly done) instead of ✅ (done). Running it
again on the same item replaces its mark, status line and log row.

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
MARKS = "(?:✅ |🟡 )?"
LOG_HEAD = "## Progress log\n"
LOG_INTRO = ("Items ticked off so far: ✅ done, 🟡 partly done. Each is marked in the master backlog "
             "and in its area file, with a status line under its heading. Tick one off with "
             "`python mark_done.py ID \"status\" [--partial]`.")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("id")
    parser.add_argument("status")
    parser.add_argument("--date", default=datetime.date.today().isoformat())
    parser.add_argument("--partial", action="store_true", help="partly done: mark 🟡, not ✅")
    args = parser.parse_args()
    item = args.id
    mark = "🟡" if args.partial else "✅"
    status_line = f"- **Status:** {mark} {args.date}: {args.status}"

    # Area file: the mark on the heading and a status line right under it.
    anchor = f'<a id="{item}"></a>'
    for area in sorted(HERE.glob("0*.md")):
        text = area.read_text(encoding="utf-8")
        if anchor not in text:
            continue
        lines = text.split("\n")
        start = next(i for i, l in enumerate(lines) if l == anchor)
        heading = next(i for i in range(start, len(lines)) if lines[i].startswith("### "))
        title = re.sub(r"^### " + MARKS, "", lines[heading])
        lines[heading] = f"### {mark} {title}"
        if lines[heading + 1].startswith("- **Status:**"):
            lines[heading + 1] = status_line
        else:
            lines.insert(heading + 1, status_line)
        area.write_text("\n".join(lines), encoding="utf-8", newline="\n")
        break
    else:
        print(f"no item {item}", file=sys.stderr)
        return 1

    # README: mark the master-backlog and quick-win rows, and log it.
    readme = HERE / "README.md"
    text = readme.read_text(encoding="utf-8")
    row = re.compile(r"^(\| \[" + re.escape(item) + r"\]\([^)]*\) \| )" + MARKS, re.M)
    text = row.sub(lambda m: m.group(1) + mark + " ", text)
    entry = f"| {args.date} | {mark} [{item}]({area.name}#{item}) | {args.status} |"
    if LOG_HEAD not in text:
        marker = "\n---\n\n## 1. Executive summary"
        block = f"\n---\n\n{LOG_HEAD}\n{LOG_INTRO}\n\n| Date | Item | Status |\n|---|---|---|\n"
        text = text.replace(marker, block + entry + "\n" + marker, 1)
    else:
        start = text.index(LOG_HEAD)
        end = text.index("\n\n", text.index("|---|---|---|", start))
        log = text[start:end]
        existing = re.compile(r"^\| [^|]* \| " + MARKS + r"\[" + re.escape(item) + r"\][^\n]*$", re.M)
        if existing.search(log):
            log = existing.sub(lambda m: entry, log)
        else:
            log += "\n" + entry
        text = text[:start] + log + text[end:]
    readme.write_text(text, encoding="utf-8", newline="\n")

    # backlog.json
    data_path = HERE / "backlog.json"
    data = json.loads(data_path.read_text(encoding="utf-8"))
    for record in data:
        if record["id"] == item:
            record["status"] = f"{'partial' if args.partial else 'done'} {args.date}: {args.status}"
    data_path.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
    print(f"{item} {mark} in {area.name}, README.md and backlog.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
