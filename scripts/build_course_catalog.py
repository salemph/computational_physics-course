#!/usr/bin/env python3
"""Build the public course catalogue from courses/*/course.json."""
import argparse
import json
import re
from pathlib import Path

REQUIRED = ("slug", "title", "description", "workspace_url")

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", default="courses")
    parser.add_argument("--output", default="course/catalog.json")
    args = parser.parse_args()
    source = Path(args.source)
    entries = []
    seen = set()
    for manifest in sorted(source.glob("*/course.json")):
        data = json.loads(manifest.read_text(encoding="utf-8"))
        missing = [key for key in REQUIRED if not data.get(key)]
        if missing:
            raise SystemExit(f"{manifest}: missing required fields: {', '.join(missing)}")
        slug = data["slug"]
        if not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", slug):
            raise SystemExit(f"{manifest}: slug must be lowercase kebab-case")
        if slug in seen:
            raise SystemExit(f"Duplicate course slug: {slug}")
        if slug != manifest.parent.name:
            raise SystemExit(f"{manifest}: slug must match folder name '{manifest.parent.name}'")
        seen.add(slug)
        data.setdefault("subtitle", "")
        data.setdefault("level", "")
        data.setdefault("category", "")
        data.setdefault("tags", [])
        data.setdefault("modules", [])
        data.setdefault("workspace_path", "")
        entries.append(data)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps({"schema_version": 1, "courses": entries}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote {len(entries)} courses to {output}")

if __name__ == "__main__":
    main()
