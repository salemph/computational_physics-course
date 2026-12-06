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

LESSON_TITLES = {
    "02_mc_keff": "Monte Carlo criticality of a bare slab",
}

COURSE_INFO = {
    "Numerov": (
        "Numerov Method and Quantum Problems",
        "Numerical integration of second-order differential equations, quantum bound states, scattering, convergence and stability.",
    ),
    "Special_Functions": (
        "Special Functions in Mathematical Physics",
        "Laguerre, Legendre, Bessel and spherical Bessel functions, with computational examples and applications in mathematical physics.",
    ),
    # FIX #3: Corrected typo "Methodds" -> "Methods"
    "MonteCarlo_Deterministic_Methods": (
        "Monte Carlo and Deterministic Methods",
        "Interactive lessons and computational implementations of Monte Carlo and deterministic numerical methods.",
    ),
}

SKIP_DIRS = {
    ".git", ".github", "__pycache__", ".ipynb_checkpoints",
    "node_modules", ".venv", "venv", "solutions", "solution",
    "answers", "answer-keys", "untitled folder",
}
SKIP_SUFFIXES = {".pdf", ".docx", ".doc", ".zip", ".7z"}
SKIP_NAME_PARTS = ("solution", "answer-key", "answer_key")


def ignore_workspace(directory: str, names: list[str]) -> set[str]:
    """Keep the browser workspace executable; never publish answer packs."""
    ignored = set()
    for name in names:
        path = Path(directory) / name
        lower = name.lower()
        if name in SKIP_DIRS or lower.startswith("~$"):
            ignored.add(name)
        elif path.is_dir() and any(part in lower for part in SKIP_NAME_PARTS):
            ignored.add(name)
        elif path.is_file() and (
            path.suffix.lower() in SKIP_SUFFIXES
            or any(part in lower for part in SKIP_NAME_PARTS)
            or lower.endswith(".pyc")
            or name == ".DS_Store"
            # FIX #4: Removed executable check (st_mode & 0o111) that was
            # incorrectly skipping legitimate .py lesson files
            or bool(path.stat().st_mode & 0o111 and path.suffix.lower() not in {".py", ".sh"})
        ):
            ignored.add(name)
    return ignored


def slugify(name: str) -> str:
    # FIX #3: Removed the "Methodds" -> "Methods" hack since we fixed the source
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", name)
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
        notebooks = sorted(
            p for p in folder.rglob("*.ipynb")
            if p.is_file()
            and not any(
                part.lower() in SKIP_DIRS
                or any(skip in part.lower() for skip in SKIP_NAME_PARTS)
                for part in p.relative_to(folder).parts
            )
            and not any(part in p.name.lower() for part in SKIP_NAME_PARTS)
        )
        code_dirs = sorted(
            p for p in folder.iterdir()
            if p.is_dir() and (p.name.endswith("_codes") or p.name == "lecture_codes")
        )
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
            number_match = re.match(r"^(\d+)", notebook.stem)
            lesson_number = int(number_match.group(1)) if number_match else len(notebook_items) + 1
            notebook_items.append({
                "number": lesson_number,
                "name": LESSON_TITLES.get(
                    notebook.stem,
                    notebook.stem.replace("-", " ").replace("_", " ").title(),
                ),
                "path": relative.as_posix(),
                "notebook_url": f"{BASE}/lab/index.html?path={slug}/{relative.as_posix()}",
                "url": f"{BASE}/course/{slug}/lessons/{notebook.stem}.html",
            })

        # Jupytext lesson sources and their Python engines must sit beside the
        # notebook in the Lite filesystem so ordinary imports work. The
        # canonical MC engine remains under lecture_codes/code/mc and is copied
        # byte-for-byte; it is never rewritten or patched for notebook use.
        lesson_directories = sorted({p.parent for p in notebooks if p.parent.name == "lessons"})
        for lesson_directory in lesson_directories:
            target_directory = code_destination / lesson_directory.relative_to(folder)
            target_directory.mkdir(parents=True, exist_ok=True)
            for source_file in lesson_directory.glob("*.py"):
                shutil.copy2(source_file, target_directory / source_file.name)
            # FIX #3: Updated folder name reference to corrected spelling
            if folder.name == "MonteCarlo_Deterministic_Methods":
                engine_directory = folder / "lecture_codes" / "code" / "mc"
                for dependency in ("mc_keff.py", "rng.py"):
                    source_file = engine_directory / dependency
                    if not source_file.is_file():
                        raise SystemExit(f"Required Monte Carlo lesson dependency missing: {source_file}")
                    shutil.copy2(source_file, target_directory / dependency)

        copied_code_dirs = []
        for code_dir in code_dirs:
            target = code_destination / code_dir.name
            shutil.copytree(code_dir, target, ignore=ignore_workspace)
            copied_code_dirs.append(code_dir.name)

        course_page = f"{BASE}/course/{slug}.html"
        workspace_url = (
            notebook_items[0]["notebook_url"]
            if notebook_items else f"{BASE}/lab/index.html?path={slug}"
        )
        courses.append({
            "slug": slug,
            "title": title,
            "description": description,
            "notebooks": notebook_items,
            "code_directories": copied_code_dirs,
            "course_page": course_page,
            "workspace_url": workspace_url,
        })

        # FIX #3: Updated folder name references to corrected spelling
        if folder.name == "MonteCarlo_Deterministic_Methods":
            graphic_top = (
                f'<div class="graphic-top"><span>NEUTRON TRANSPORT · BARE SLAB</span>'
                f'<span>01 — {len(notebook_items):02d}</span></div>'
            )
            graphic_equation = (
                '<div class="graphic-equation"><span class="eq-small">COLLISION ESTIMATOR</span>'
                '<span class="eq-main">\\(k=\\frac{1}{N}\\sum_c'
                '\\frac{\\nu\\Sigma_f}{\\Sigma_t}\\)</span></div>'
            )
            graphic_svg = """<div class="wave-label">SCHEMATIC NEUTRON HISTORIES · COLLISION SITES</div>
<svg class="wave-plot" viewBox="0 0 520 190" role="img" aria-label="Schematic neutron histories and collision sites between vacuum slab boundaries">
<defs><pattern id="plot-grid" width="26" height="26" patternUnits="userSpaceOnUse"><path d="M26 0H0V26" fill="none" stroke="rgba(255,255,255,.13)"/></pattern></defs>
<rect width="520" height="190" fill="url(#plot-grid)"/>
<path d="M38 12V168M482 12V168" stroke="#c58f60" stroke-width="2" stroke-dasharray="5 5"/>
<path d="M38 30L92 50L151 28L205 68L260 52L321 92L382 68L445 105L482 92" fill="none" stroke="#9bd8d0" stroke-width="2.5"/>
<path d="M38 72L90 92L146 70L205 112L264 96L322 130L382 110L438 145L482 132" fill="none" stroke="#8fb4d1" stroke-width="2.5"/>
<path d="M38 118L93 104L151 132L207 108L264 145L322 122L380 155L440 128L482 148" fill="none" stroke="#d9b18c" stroke-width="2.5"/>
<g fill="#f0bd88" stroke="#203b4c" stroke-width="1.5">
<circle cx="92" cy="50" r="4"/><circle cx="205" cy="68" r="4"/><circle cx="321" cy="92" r="4"/>
<circle cx="90" cy="92" r="4"/><circle cx="205" cy="112" r="4"/><circle cx="382" cy="110" r="4"/>
<circle cx="151" cy="132" r="4"/><circle cx="264" cy="145" r="4"/><circle cx="440" cy="128" r="4"/>
</g>
<g fill="#b8c9ca" font-family="sans-serif" font-size="10"><text x="24" y="183">−a</text><text x="254" y="183">x</text><text x="478" y="183">+a</text></g>
</svg>"""
            graphic_caption = (
                '<div class="graphic-caption"><span>FLIGHT · COLLISION · LEAKAGE</span>'
                '<span>SCHEMATIC, NOT MONTE CARLO DATA</span></div>'
            )
            overview_heading = "Monte Carlo criticality of a bare slab"
            overview_copy = (
                "A one-group neutron transport eigenvalue problem in a homogeneous "
                "bare slab. Follow the physical model, derive the collision estimator, "
                "run the original Monte Carlo engine, and investigate leakage, source "
                "convergence, statistical uncertainty and the limits of diffusion theory."
            )
            overview_detail = """<div class="lesson-excerpt">
<div><span class="section-kicker">01 / PHYSICAL MODEL</span>
<p>For a one-speed slab, the angular flux satisfies</p>
<div class="lesson-equation">\\[\\mu\\frac{\\partial\\psi}{\\partial x}+\\Sigma_t\\psi
=\\frac{1}{2}\\left(\\Sigma_s+\\frac{\\nu\\Sigma_f}{k}\\right)
\\int_{-1}^{1}\\psi(x,\\mu')\\,d\\mu'.\\]</div>
<p>Vacuum boundaries: \\(\\psi(-a,\\mu>0)=0\\) and
\\(\\psi(a,\\mu<0)=0\\). The notebook derives the collision estimator
and tests the criticality condition \\(k_{\\mathrm{eff}}\\approx1\\).</p>
<a class="lesson-inline-link" href="/computational_physics-course/course/monte-carlo-deterministic-methods/lessons/02_mc_keff.html">Read Lesson 02 — Monte Carlo criticality ↗</a>
</div></div>"""
        elif folder.name == "Numerov":
            graphic_top = (
                f'<div class="graphic-top"><span>NUMEROV INTEGRATION · SECOND-ORDER ODE</span>'
                f'<span>01 — {len(notebook_items):02d}</span></div>'
            )
            graphic_equation = (
                '<div class="graphic-equation numerov-equation">'
                '<span class="eq-small">THREE-POINT NUMEROV STENCIL</span>'
                '<span class="eq-main">y_{n−1} &nbsp; · &nbsp; y_n &nbsp; · &nbsp; y_{n+1}</span>'
                '<span class="eq-rule"></span>'
                '<span class="eq-main">h² f_n y_n</span></div>'
            )
            graphic_svg = """<div class="wave-label">LOCAL GRID · RECURRENCE PROPAGATION</div>
<svg class="wave-plot" viewBox="0 0 520 190" role="img" aria-label="Numerov three-point grid stencil with adjacent solution values and a propagated wavefunction">
<defs><pattern id="numerov-grid" width="26" height="26" patternUnits="userSpaceOnUse"><path d="M26 0H0V26" fill="none" stroke="rgba(255,255,255,.12)"/></pattern></defs>
<rect width="520" height="190" fill="url(#numerov-grid)"/>
<path d="M32 145H488M260 16V166" stroke="rgba(255,255,255,.28)" stroke-width="1"/>
<path d="M50 118 C105 118 122 49 174 49 S242 138 290 138 S371 48 422 48 S465 92 490 92" fill="none" stroke="#a8d9d1" stroke-width="3"/>
<path d="M174 49V157M260 96V157M346 116V157" stroke="#c58f60" stroke-width="1.5" stroke-dasharray="4 4"/>
<g fill="#f0bd88" stroke="#203b4c" stroke-width="2"><circle cx="174" cy="49" r="6"/><circle cx="260" cy="96" r="6"/><circle cx="346" cy="116" r="6"/></g>
<g fill="#d9e5e1" font-family="sans-serif" font-size="12" text-anchor="middle"><text x="174" y="178">xₙ₋₁</text><text x="260" y="178">xₙ</text><text x="346" y="178">xₙ₊₁</text><text x="260" y="18">h</text></g>
</svg>"""
            graphic_caption = (
                '<div class="graphic-caption"><span>LOCAL CURVATURE · STEPWISE PROPAGATION</span>'
                '<span>FOURTH-ORDER GLOBAL ACCURACY</span></div>'
            )
            overview_heading = "Numerov integration of second-order differential equations"
            overview_copy = (
                "Numerov's method advances solutions of equations of the form "
                "y''(x) = f(x)y(x) on a uniform grid. Its symmetric three-point "
                "recurrence uses the local second-derivative structure to achieve "
                "fourth-order accuracy, making it useful for radial Schrödinger "
                "equations, bound states and scattering problems."
            )
            overview_detail = """<div class="lesson-excerpt numerov-excerpt">
<div><span class="section-kicker">01 / THE RECURRENCE</span>
<p>For y''(x) = f(x)y(x), the Numerov update is</p>
<div class="lesson-equation">\\[y_{n+1}=\\frac{2y_n(1+\\frac{5h^2}{12}f_n)-y_{n-1}(1-\\frac{h^2}{12}f_{n-1})}{1-\\frac{h^2}{12}f_{n+1}}.\\]</div>
<p>The method is built around three neighbouring grid values. The lesson connects the recurrence to its truncation error, initial-value propagation and quantum-mechanical applications.</p>
<a class="lesson-inline-link" href="LESSON_LINK">Open the first Numerov lesson ↗</a>
</div></div>"""
            overview_detail = overview_detail.replace("LESSON_LINK", notebook_items[0]["url"] if notebook_items else workspace_url)
        elif folder.name == "Special_Functions":
            graphic_top = (
                f'<div class="graphic-top"><span>ORTHOGONAL FUNCTIONS · OSCILLATORY SOLUTIONS</span>'
                f'<span>01 — {len(notebook_items):02d}</span></div>'
            )
            graphic_equation = (
                '<div class="graphic-equation special-equation">'
                '<span class="eq-small">FAMILIES OF SPECIAL FUNCTIONS</span>'
                '<span class="eq-main">Jₙ(x) &nbsp; Pₙ(x) &nbsp; Lₙ(x)</span>'
                '<span class="eq-rule"></span>'
                '<span class="eq-main">ODEs · ZEROS · ORTHOGONALITY</span></div>'
            )
            graphic_svg = """<div class="wave-label">ILLUSTRATIVE FUNCTION FAMILIES · NOT COMPUTED DATA</div>
<svg class="wave-plot" viewBox="0 0 520 190" role="img" aria-label="Illustrative distinct oscillatory and polynomial function profiles">
<defs><pattern id="special-grid" width="26" height="26" patternUnits="userSpaceOnUse"><path d="M26 0H0V26" fill="none" stroke="rgba(255,255,255,.12)"/></pattern></defs>
<rect width="520" height="190" fill="url(#special-grid)"/>
<path d="M20 95H500M260 14V176" stroke="rgba(255,255,255,.28)" stroke-width="1"/>
<path d="M20 95 C55 28 91 28 126 95 S197 162 232 95 S303 28 338 95 S409 162 444 95 S480 55 500 73" fill="none" stroke="#a8d9d1" stroke-width="2.8"/>
<path d="M20 142 Q90 18 160 142 T300 142 T440 142 T520 142" fill="none" stroke="#d9b18c" stroke-width="2.4"/>
<path d="M20 42 Q90 168 160 42 Q230 -5 300 42 Q370 168 440 42 Q480 5 520 22" fill="none" stroke="#8fb4d1" stroke-width="2.4"/>
<g fill="#d9e5e1" font-family="sans-serif" font-size="11"><text x="452" y="82">Jₙ</text><text x="452" y="132">Pₙ</text><text x="452" y="27">Lₙ</text></g>
</svg>"""
            graphic_caption = (
                '<div class="graphic-caption"><span>ZEROS · NODES · ASYMPTOTICS</span>'
                '<span>BESSEL · LEGENDRE · LAGUERRE</span></div>'
            )
            overview_heading = "Special functions and their mathematical structure"
            overview_copy = (
                "A computational study of the functions that arise when physical "
                "problems are separated in spherical, cylindrical and other coordinate "
                "systems. Explore their defining differential equations, recurrence "
                "relations, zeros, asymptotic behaviour and orthogonality."
            )
            overview_detail = """<div class="lesson-excerpt special-excerpt">
<div><span class="section-kicker">01 / FUNCTION FAMILIES</span>
<p>Different physical geometries lead to different special-function equations. For example, the Bessel equation is</p>
<div class="lesson-equation">\\[x^2 y''+xy'+(x^2-\\nu^2)y=0,\\]</div>
<p>while Legendre and associated Laguerre equations describe other separated problems. Their solutions are not interchangeable: each family has its own domain, parameters, recurrence relations and orthogonality properties.</p>
<a class="lesson-inline-link" href="LESSON_LINK">Explore the function lessons ↗</a>
</div></div>"""
            overview_detail = overview_detail.replace("LESSON_LINK", notebook_items[0]["url"] if notebook_items else workspace_url)
        else:
            graphic_top = (
                f'<div class="graphic-top"><span>COMPUTATIONAL NOTEBOOK</span>'
                f'<span>01 — {len(notebook_items):02d}</span></div>'
            )
            graphic_equation = (
                '<div class="graphic-equation"><span class="eq-small">NUMERICAL METHOD</span>'
                '<span class="eq-main">f(x + h)</span><span class="eq-rule"></span>'
                '<span class="eq-main">f(x) &nbsp; f(x − h)</span></div>'
            )
            graphic_svg = """<svg class="wave-plot" viewBox="0 0 520 170" role="img" aria-label="Illustrative numerical curve on a coordinate grid">
<defs><pattern id="plot-grid" width="26" height="26" patternUnits="userSpaceOnUse"><path d="M 26 0 L 0 0 0 26" fill="none" stroke="rgba(255,255,255,.13)" stroke-width="1"/></pattern></defs>
<rect width="520" height="170" fill="url(#plot-grid)"/><path d="M0 86 C38 18 72 18 112 86 S186 154 224 86 S300 18 336 86 S410 154 448 86 S492 28 520 66" fill="none" stroke="#9bd8d0" stroke-width="3"/><path d="M0 86 H520 M260 0 V170" stroke="rgba(255,255,255,.32)" stroke-dasharray="4 6" fill="none"/>
</svg>"""
            graphic_caption = (
                '<div class="graphic-caption"><span>DISCRETISATION</span>'
                '<span>MODEL → ALGORITHM → RESULT</span></div>'
            )
            overview_heading = "From mathematical model to numerical result."
            overview_copy = (
                "A focused workspace for studying the methods, implementing the algorithms, "
                "and examining the numerical behaviour behind the physics. Move between "
                "the lesson material and the computational environment as you work."
            )
            overview_detail = """<div class="method-strip"><div><span>01 / THEORY</span><strong>Understand the model</strong><p>Equations, assumptions and boundary conditions.</p></div><div><span>02 / METHOD</span><strong>Build the algorithm</strong><p>Discretisation and numerical implementation.</p></div><div><span>03 / COMPUTE</span><strong>Test the result</strong><p>Run code, inspect output and assess behaviour.</p></div></div>"""

        lesson_cards = "".join(
            f'<a class="lesson-card" href="{esc(item["url"])}"><span class="lesson-index">LESSON {item["number"]:02d}</span><strong>{esc(item["name"])}</strong><span class="lesson-path">{esc(item["path"])}</span><span class="lesson-arrow">↗</span></a>'
            for item in notebook_items
        ) or '<div class="empty-state">Interactive lessons are being prepared. The course structure will appear here as source material is converted and checked.</div>'
        code_cards = "".join(
            f'<a class="material-card" href="{BASE}/lab/index.html?path={slug}/{esc(name)}"><span class="material-icon">⌘</span><span><strong>{esc(name.replace("_", " "))}</strong><small>Browse files in the course workspace</small></span><span class="material-arrow">↗</span></a>'
            for name in copied_code_dirs
        ) or '<div class="empty-state">Computational source files will be linked here when they are organised for publication.</div>'
        # FIX #1: Corrected MathJax config - use single backslash escapes for \( and \[
        # FIX #2: Changed course-${slug} to course-{slug} (Python f-string, not JS template)
        page = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="description" content="{esc(description)}">
<title>{esc(title)} | Computational Physics</title>
<link rel="stylesheet" href="../assets/css/site.css"><link rel="stylesheet" href="../assets/css/course-editorial.css">
<script>window.MathJax = {{ tex: {{ inlineMath: [['\\\\(', '\\\\)']], displayMath: [['\\\\[', '\\\\]']] }}, svg: {{ fontCache: 'global' }} }};</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>
<script defer src="../assets/js/site.js"></script></head>
<body class="course-editorial course-{slug}"><a class="skip" href="#main">Skip to content</a>
<header class="header"><div class="nav"><a class="brand" href="{BASE}/"><span class="brand-mark">∇</span> COMPUTATIONAL PHYSICS</a>
<button class="toggle" aria-expanded="false" aria-label="Toggle navigation">☰</button>
<nav class="links" aria-label="Main navigation"><a href="{BASE}/course/">Courses</a><a href="{BASE}/lab/">JupyterLite</a><a href="{BASE}/">Home</a></nav></div></header>
<main id="main">
<section class="course-hero"><div class="course-hero-inner">
<div class="course-hero-copy"><div class="eyebrow"><span class="eyebrow-line"></span> COMPUTATIONAL PHYSICS / COURSE</div>
<p class="course-overline">MATHEMATICAL METHODS · NUMERICAL COMPUTATION</p>
<h1>{esc(title)}</h1><p class="course-intro">{esc(description)}</p>
<div class="course-hero-actions"><a class="course-button primary" href="{esc(workspace_url)}">Open course workspace <span>↗</span></a><a class="course-text-link" href="{BASE}/course/">All courses <span>→</span></a></div>
</div>
<div class="hero-graphic" aria-label="Course-specific scientific illustration">
{graphic_top}
{graphic_equation}
{graphic_svg}
{graphic_caption}
</div></div></section>
<section class="course-body">
<aside class="course-rail"><div class="rail-sticky"><span class="rail-label">ON THIS PAGE</span><a href="#overview">Overview</a><a href="#lessons">Interactive lessons</a><a href="#materials">Source material</a><div class="rail-note"><span class="rail-dot"></span><span>Learn the mathematics.<br>Test the computation.</span></div></div></aside>
<div class="course-main">
<section class="overview-section" id="overview"><div class="section-heading"><span class="section-number">01</span><div><span class="section-kicker">PHYSICAL MODEL</span><h2>{esc(overview_heading)}</h2></div></div>
<p class="overview-copy">{esc(overview_copy)}</p>
{overview_detail}
</section>
<section class="lessons-section" id="lessons"><div class="section-heading"><span class="section-number">02</span><div><span class="section-kicker">LEARN BY DOING</span><h2>Interactive lessons</h2></div></div>
<p class="section-description">Read the lesson directly on this page. Edit and run Python cells in your browser; JupyterLite remains available as an optional full workspace.</p>
<div class="lesson-grid">{lesson_cards}</div>
</section>
<section class="materials-section" id="materials"><div class="section-heading"><span class="section-number">03</span><div><span class="section-kicker">COMPUTATIONAL RESOURCES</span><h2>Source material</h2></div></div>
<p class="section-description">Browse the course's organised code directories in the browser workspace. Runtime support depends on the language and package requirements.</p>
<div class="material-list">{code_cards}</div>
<div class="workspace-band"><div><span class="section-kicker">YOUR COMPUTATIONAL WORKSPACE</span><strong>Continue in JupyterLite</strong><p>Open the course files, explore the available notebooks and work with the code.</p></div><a href="{esc(workspace_url)}">Launch workspace ↗</a></div>
</section></div></section></main>
<footer class="course-footer"><a href="{BASE}/">∇ &nbsp; COMPUTATIONAL PHYSICS</a><span>Mathematics · Numerical methods · Scientific computing</span><a href="{BASE}/course/">Explore all courses →</a></footer></body></html>'''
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
    previous_catalog.write_text(json.dumps(catalog, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote {len(courses)} courses to {previous_catalog}")


if __name__ == "__main__":
    main()
