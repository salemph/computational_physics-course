#!/usr/bin/env python3
"""Publish interactive course notebooks and source code to GitHub Pages.

PDFs remain in the source repository for authoring/reference, but are never
copied to the public Pages branch. Each course folder is discovered from
lecture/<course>/; notebooks are copied into the JupyterLite content tree.
"""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "lecture"
SITE = ROOT / "site"
COURSE_OUT = SITE / "course"
FILES_OUT = SITE / "files"
BASE = "/computational_physics-course"

COURSE_INFO = {
    "Numerov": (
        "Numerov Method and Quantum Problems",
        "Numerical integration of second-order differential equations, quantum bound states, scattering, convergence and stability.",
    ),
    "Special_Functions": (
        "Special Functions in Mathematical Physics",
        "Laguerre, Legendre, Bessel and spherical Bessel functions, with computational examples and applications in mathematical physics.",
    ),
    "MonteCarlo_Deterministic_Methodds": (
        "Monte Carlo and Deterministic Methods",
        "Interactive lessons and computational implementations of Monte Carlo and deterministic numerical methods.",
    ),
}

IGNORE = shutil.ignore_patterns(
    ".git", ".github", ".DS_Store", "__pycache__", "*.pyc",
    ".ipynb_checkpoints", "node_modules", ".venv", "venv",
)


def slugify(name: str) -> str:
    name = name.replace("Methodds", "Methods")
    name = re.sub(r"([a-z0-9])([A-Z])", r"\\1-\\2", name)
    return re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()


def esc(value: str) -> str:
    return (value.replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;").replace('"', "&quot;"))


def main() -> None:
    if not SOURCE.is_dir():
        raise SystemExit(f"Course source directory not found: {SOURCE}")
    COURSE_OUT.mkdir(parents=True, exist_ok=True)
    FILES_OUT.mkdir(parents=True, exist_ok=True)

    previous_catalog = COURSE_OUT / "catalog.json"
    old_slugs = []
    if previous_catalog.exists():
        try:
            old_slugs = [c.get("slug") for c in json.loads(previous_catalog.read_text()).get("courses", [])]
        except (ValueError, OSError):
            pass

    courses = []
    for folder in sorted(p for p in SOURCE.iterdir() if p.is_dir() and p.name != "references"):
        notebooks = sorted(p for p in folder.rglob("*.ipynb") if p.is_file())
        code_dirs = sorted(p for p in folder.iterdir() if p.is_dir() and (p.name.endswith("_codes") or p.name == "lecture_codes"))
        if not notebooks and not code_dirs:
            continue

        slug = slugify(folder.name)
        title, description = COURSE_INFO.get(
            folder.name, (re.sub(r"[_-]+", " ", folder.name).title(), "Interactive course lessons and computational resources.")
        )

        course_destination = COURSE_OUT / slug
        code_destination = FILES_OUT / slug
        shutil.rmtree(course_destination, ignore_errors=True)
        shutil.rmtree(code_destination, ignore_errors=True)
        course_destination.mkdir(parents=True, exist_ok=True)
        code_destination.mkdir(parents=True, exist_ok=True)

        notebook_items = []
        for notebook in notebooks:
            relative = notebook.relative_to(folder)
            target = code_destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(notebook, target)
            notebook_items.append({
                "name": notebook.stem.replace("-", " ").replace("_", " ").title(),
                "path": relative.as_posix(),
                "url": f"{BASE}/lab/index.html?path={slug}/{relative.as_posix()}",
            })

        copied_code_dirs = []
        for code_dir in code_dirs:
            target = code_destination / code_dir.name
            shutil.copytree(code_dir, target, ignore=IGNORE)
            copied_code_dirs.append(code_dir.name)

        course_page = f"{BASE}/course/{slug}.html"
        workspace_url = f"{BASE}/lab/index.html?path={slug}"
        courses.append({
            "slug": slug,
            "title": title,
            "description": description,
            "notebooks": notebook_items,
            "code_directories": copied_code_dirs,
            "course_page": course_page,
            "workspace_url": workspace_url,
        })

        lesson_cards = "".join(
            f'<li><a href="{esc(item["url"])}">{esc(item["name"])} <span aria-hidden="true">↗</span></a><span>Interactive JupyterLite lesson · {esc(item["path"])}</span></li>'
            for item in notebook_items
        ) or "<li>Interactive lessons are being prepared for this course.</li>"
        code_list = "".join(f"<li>{esc(name)}</li>" for name in copied_code_dirs) or "<li>Course code will be added alongside the lessons.</li>"
        page = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)} | Computational Physics</title>
<link rel="stylesheet" href="../assets/css/site.css"><script defer src="../assets/js/site.js"></script></head>
<body><a class="skip" href="#main">Skip to content</a>
<header class="header"><div class="nav"><a class="brand" href="{BASE}/"><span class="brand-mark">∇</span> COMPUTATIONAL PHYSICS</a>
<button class="toggle" aria-expanded="false" aria-label="Toggle navigation">☰</button>
<nav class="links" aria-label="Main navigation"><a href="{BASE}/course/">Courses</a><a href="{BASE}/lab/">JupyterLite</a><a href="{BASE}/">Home</a></nav></div></header>
<main id="main"><section class="hero"><div class="kicker">COMPUTATIONAL PHYSICS · INTERACTIVE COURSE</div>
<h1>{esc(title)}</h1><p>{esc(description)}</p>
<div class="actions"><a class="btn" href="{esc(workspace_url)}">Open course workspace ↗</a></div></section>
<section class="wrap"><div class="section-kicker">01 / INTERACTIVE LESSONS</div><h2 class="section-title">Learn, edit, and run.</h2>
<p class="lead">Lessons open in JupyterLite. Explanations, equations, Python code cells and computed outputs are part of the notebook; edit a cell and run it in your browser.</p>
<ul class="resource-list">{lesson_cards}</ul></section>
<section class="wrap" style="padding-top:0"><div class="section-kicker">02 / SOURCE CODE</div><h2 class="section-title">Computational material.</h2>
<p class="lead">Supporting source files are available in the course workspace. Python notebooks run in the browser; other languages may require a separate runtime.</p>
<ul class="resource-list">{code_list}</ul><div class="actions"><a class="btn" href="{esc(workspace_url)}">Browse course files in JupyterLite ↗</a></div></section>
</main><footer class="footer"><a href="{BASE}/">COMPUTATIONAL PHYSICS</a><span>Academic course &amp; scientific computing resources</span><span>© 2026</span></footer></body></html>'''
        (COURSE_OUT / f"{slug}.html").write_text(page, encoding="utf-8")
        print(f"Published {folder.name}: {len(notebook_items)} notebooks, {len(copied_code_dirs)} code directories; no PDFs")

    current_slugs = {course["slug"] for course in courses}
    for old_slug in old_slugs:
        if old_slug and old_slug not in current_slugs:
            (COURSE_OUT / f"{old_slug}.html").unlink(missing_ok=True)
            shutil.rmtree(COURSE_OUT / old_slug, ignore_errors=True)
            shutil.rmtree(FILES_OUT / old_slug, ignore_errors=True)

    for legacy in ("Numerov_codes", "Numerov_exercise_codes", "Special_Functions_codes", "numerov-special-functions"):
        shutil.rmtree(FILES_OUT / legacy, ignore_errors=True)

    catalog = {"schema_version": 3, "courses": courses}
    previous_catalog.write_text(json.dumps(catalog, indent=2, ensure_ascii=False) + "\\n", encoding="utf-8")
    print(f"Wrote {len(courses)} courses to {previous_catalog}")


if __name__ == "__main__":
    main()
