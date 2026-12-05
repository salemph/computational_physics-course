#!/usr/bin/env python3
"""Publish course PDFs to the website and source code to the JupyterLite file tree.

Source layout:
  lecture/<Course>/*.pdf
  lecture/<Course>/<code-directory>/**

No per-course metadata files are required. The course folders are the source of truth.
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
        "Lecture notes, exercises and computational implementations of Monte Carlo and deterministic numerical methods.",
    ),
}

IGNORE = shutil.ignore_patterns(
    ".git", ".github", ".DS_Store", "__pycache__", "*.pyc",
    ".ipynb_checkpoints", "node_modules", ".venv", "venv",
)


def slugify(name: str) -> str:
    name = name.replace("Methodds", "Methods")
    name = re.sub(r"([a-z0-9])([A-Z])", r"\\1-\\2", name)
    name = re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()
    return name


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
        pdfs = sorted(p for p in folder.rglob("*") if p.is_file() and p.suffix.lower() == ".pdf")
        code_dirs = sorted(p for p in folder.iterdir() if p.is_dir() and (p.name.endswith("_codes") or p.name == "lecture_codes"))
        if not pdfs and not code_dirs:
            continue

        slug = slugify(folder.name)
        title, description = COURSE_INFO.get(
            folder.name, (re.sub(r"[_-]+", " ", folder.name).title(), "Course notes and computational resources.")
        )

        # Replace generated outputs for this course, preventing stale files after source changes.
        pdf_destination = COURSE_OUT / slug
        code_destination = FILES_OUT / slug
        shutil.rmtree(pdf_destination, ignore_errors=True)
        shutil.rmtree(code_destination, ignore_errors=True)
        pdf_destination.mkdir(parents=True, exist_ok=True)
        code_destination.mkdir(parents=True, exist_ok=True)

        published_pdfs = []
        for pdf in pdfs:
            relative = pdf.relative_to(folder)
            target = pdf_destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(pdf, target)
            published_pdfs.append({
                "name": pdf.name,
                "path": relative.as_posix(),
                "url": f"{BASE}/course/{slug}/{relative.as_posix()}",
            })

        copied_code_dirs = []
        for code_dir in code_dirs:
            target = code_destination / code_dir.name
            shutil.copytree(code_dir, target, ignore=IGNORE)
            copied_code_dirs.append(code_dir.name)

        workspace_path = slug if copied_code_dirs else ""
        course_page = f"{BASE}/course/{slug}.html"
        workspace_url = (
            f"{BASE}/lab/index.html?path={slug}" if workspace_path else ""
        )
        courses.append({
            "slug": slug,
            "title": title,
            "description": description,
            "pdfs": published_pdfs,
            "code_directories": copied_code_dirs,
            "workspace_path": workspace_path,
            "course_page": course_page,
            "workspace_url": workspace_url,
        })

        pdf_links = "".join(
            f'<li><a href="{esc(item["url"])}" target="_blank" rel="noopener">{esc(item["name"])}</a><span>PDF · {esc(item["path"])}</span></li>'
            for item in published_pdfs
        ) or "<li>PDF materials will be published here.</li>"
        workspace_block = (
            f'<a class="btn" href="{esc(workspace_url)}">Open course code in JupyterLite ↗</a>'
            if workspace_url else "<p>Code workspace is not available for this course yet.</p>"
        )
        code_list = "".join(f"<li>{esc(name)}</li>" for name in copied_code_dirs) or "<li>No code directory detected.</li>"
        page = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)} | Computational Physics</title>
<link rel="stylesheet" href="../assets/css/site.css"><script defer src="../assets/js/site.js"></script></head>
<body><a class="skip" href="#main">Skip to content</a>
<header class="header"><div class="nav"><a class="brand" href="{BASE}/"><span class="brand-mark">∇</span> COMPUTATIONAL PHYSICS</a>
<button class="toggle" aria-expanded="false" aria-label="Toggle navigation">☰</button>
<nav class="links" aria-label="Main navigation"><a href="{BASE}/course/">Courses</a><a href="{BASE}/lab/">JupyterLite</a><a href="{BASE}/">Home</a></nav></div></header>
<main id="main"><section class="hero"><div class="kicker">COMPUTATIONAL PHYSICS · COURSE MATERIAL</div>
<h1>{esc(title)}</h1><p>{esc(description)}</p><div class="actions">{workspace_block}</div></section>
<section class="wrap"><div class="section-kicker">01 / COURSE DOCUMENTS</div><h2 class="section-title">Lecture notes and exercises.</h2>
<p class="lead">Select a PDF to read it directly in your browser or download it using the PDF viewer controls.</p>
<ul class="resource-list">{pdf_links}</ul></section>
<section class="wrap" style="padding-top:0"><div class="section-kicker">02 / COMPUTATIONAL MATERIAL</div><h2 class="section-title">Code workspace.</h2>
<p class="lead">The course source files are copied into the JupyterLite workspace. Open the course folder to browse Python, Fortran, data files and figures available for this course.</p>
<ul class="resource-list">{code_list}</ul><div class="actions">{workspace_block}</div></section>
</main><footer class="footer"><a href="{BASE}/">COMPUTATIONAL PHYSICS</a><span>Academic course &amp; scientific computing resources</span><span>© 2026</span></footer></body></html>'''
        (COURSE_OUT / f"{slug}.html").write_text(page, encoding="utf-8")
        print(f"Published {folder.name}: {len(published_pdfs)} PDFs, {len(copied_code_dirs)} code directories")

    # Remove old generated course pages and workspaces that are no longer in lecture/.
    current_slugs = {course["slug"] for course in courses}
    for old_slug in old_slugs:
        if old_slug and old_slug not in current_slugs:
            (COURSE_OUT / f"{old_slug}.html").unlink(missing_ok=True)
            shutil.rmtree(COURSE_OUT / old_slug, ignore_errors=True)
            shutil.rmtree(FILES_OUT / old_slug, ignore_errors=True)

    # Remove obsolete flat code copies from the previous PT724_drali publishing layout.
    for legacy in ("Numerov_codes", "Numerov_exercise_codes", "Special_Functions_codes", "numerov-special-functions"):
        shutil.rmtree(FILES_OUT / legacy, ignore_errors=True)

    catalog = {"schema_version": 2, "courses": courses}
    previous_catalog.parent.mkdir(parents=True, exist_ok=True)
    previous_catalog.write_text(json.dumps(catalog, indent=2, ensure_ascii=False) + "\\n", encoding="utf-8")
    print(f"Wrote {len(courses)} courses to {previous_catalog}")


if __name__ == "__main__":
    main()
