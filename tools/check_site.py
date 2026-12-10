#!/usr/bin/env python3
"""Check the site's data files before publishing. Run from the site root: python3 tools/check_site.py"""
import json, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
errors = []

def load(rel):
    try:
        with open(os.path.join(ROOT, rel), encoding="utf-8") as f:
            return json.load(f)
    except Exception as e:  # noqa: BLE001
        errors.append(f"{rel}: {e}")
        return None

papers = load("papers/index.json")
ids = set()
if papers:
    for i, p in enumerate(papers.get("papers", [])):
        where = f"papers/index.json entry {i}"
        for k in ("id", "title", "date", "abstract"):
            if not p.get(k):
                errors.append(f"{where}: missing '{k}'")
        pid = p.get("id", "")
        if not re.fullmatch(r"[a-z0-9-]+", pid or ""):
            errors.append(f"{where}: id '{pid}' must be lowercase letters, digits, hyphens")
            continue
        if pid in ids:
            errors.append(f"{where}: duplicate id '{pid}'")
        ids.add(pid)
        if not re.fullmatch(r"\d{4}-\d{2}-\d{2}", p.get("date", "")):
            errors.append(f"{where}: date must be YYYY-MM-DD")
        if not os.path.isfile(os.path.join(ROOT, "papers", pid, "paper.md")):
            errors.append(f"{where}: papers/{pid}/paper.md not found")
        if p.get("pdf") and not os.path.isfile(os.path.join(ROOT, "papers", pid, p["pdf"])):
            errors.append(f"{where}: PDF papers/{pid}/{p['pdf']} not found")

work = load("data/work.json")
if work:
    for i, it in enumerate(work.get("items", [])):
        where = f"data/work.json item {i} ({it.get('title', '?')[:40]})"
        if it.get("program") not in work.get("programs", {}):
            errors.append(f"{where}: unknown program '{it.get('program')}'")
        if it.get("status") not in work.get("statuses", {}):
            errors.append(f"{where}: unknown status '{it.get('status')}'")
        for k in ("title", "question", "answer"):
            if not it.get(k):
                errors.append(f"{where}: missing '{k}'")
        for l in it.get("links", []):
            m = re.match(r"paper\.html\?id=(.+)$", l.get("href", ""))
            if m and m.group(1) not in ids:
                errors.append(f"{where}: links to unknown paper '{m.group(1)}'")

# Guard against accidentally publishing private material.
# Skip only the repo's own .git and the top-level vendored lib/ (matched relative to ROOT,
# so a checkout under e.g. /var/lib/... is still scanned).
for dirpath, dirnames, files in os.walk(ROOT):
    rel = os.path.relpath(dirpath, ROOT)
    dirnames[:] = [d for d in dirnames if d != ".git" and not (rel == "." and d == "lib")]
    for fn in files:
        if "PRIVATE" in fn.upper():
            errors.append(f"{os.path.relpath(os.path.join(dirpath, fn), ROOT)}: file name says PRIVATE")

if errors:
    print("\n".join("ERROR " + e for e in errors))
    sys.exit(1)
print(f"OK ({len(ids)} papers, {len(work.get('items', [])) if work else 0} work items)")
