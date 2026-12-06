#!/usr/bin/env python3
"""Emit Sphinx toctree index.rst files from course manifests."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MANIFESTS = ROOT / "courses"
DOCS = ROOT / "docs"


def emit_course_index(slug: str, manifest: dict) -> None:
    title = manifest.get("title", slug.replace("-", " ").title())
    underline = "=" * len(title)
    lines = [title, underline, "", ".. toctree::", "   :numbered:", "   :maxdepth: 1", ""]
    for lesson in manifest.get("lessons", []):
        # Sphinx uses the filename stem, without .html
        stem = Path(lesson["file"]).stem
        lines.append(f"   {stem}")
    out = DOCS / slug / "index.rst"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out}")


def emit_root_index(slugs: list[str]) -> None:
    lines = [
        "Computational Physics",
        "=====================",
        "",
        ".. toctree::",
        "   :maxdepth: 2",
        "   :caption: Courses",
        "",
    ]
    for slug in slugs:
        lines.append(f"   {slug}/index")
    out = DOCS / "index.rst"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out}")


def main() -> None:
    slugs = []
    for manifest_path in sorted(MANIFESTS.glob("*/course.json")):
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
        slug = data["slug"]
        slugs.append(slug)
        emit_course_index(slug, data)
    emit_root_index(slugs)


if __name__ == "__main__":
    main()
