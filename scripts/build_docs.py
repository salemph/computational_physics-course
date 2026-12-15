#!/usr/bin/env python3
"""Generate the Sphinx sources of the course website from the manuscripts.

    python3 scripts/build_docs.py            # writes docs/<course>/..., docs/_static/code, site/index.html
    sphinx-build -b html docs site/docs

Sources of truth (edit these, then re-run this script):
  * Numerov            lecture/Numerov/Numerov_codes/numerov-special-functions/vol1_numerov/docs/{course,solutions}/*.md
  * Special functions  lecture/Numerov/Numerov_codes/numerov-special-functions/vol2_special_functions/docs/part*.md
  * Monte Carlo        lecture/MonteCarlo_Deterministic_Methods/manuscript/mc_course.md
  * programs           the python/, fortran/, exercises/ and lecture_codes/code/ folders next to them

Organisation of the generated site
  course  ->  subject (one Part / Chapter / Appendix, a folder with an index page)
          ->  sub-subject (one "##" section, its own page; "###" headings become the on-page contents)
Every {{CODE:lang:path}} placeholder becomes a runnable cell (directive ``runcode``):
Python runs in the browser (Pyodide), Fortran on Compiler Explorer.
"""
import html
import importlib.util
import json
import pathlib
import re
import shutil
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
DOCS = ROOT / 'docs'
SITE = ROOT / 'site'
CODE_OUT = DOCS / '_static' / 'code'
NSF = ROOT / 'lecture/Numerov/Numerov_codes/numerov-special-functions'
V1, V2 = NSF / 'vol1_numerov', NSF / 'vol2_special_functions'
MC = ROOT / 'lecture/MonteCarlo_Deterministic_Methods'
REPO_URL = 'https://github.com/salemph/computational_physics-course'

CODE_SUFFIXES = {'.py', '.f90', '.F90', '.txt', '.dat', '.i', '.inp', '.cc', '.hh', '.mac', '.json', '.csv'}

COURSES = [
    dict(
        slug='numerov', ns='numerov', number='01',
        title='The Numerov Method for the One-Dimensional Schrödinger Equation',
        short='Numerov Method and Quantum Problems',
        blurb='Fourth-order integration of the Schrödinger equation: free particle, square barrier and '
              'harmonic oscillator — starting values, discontinuities, instability, convergence and round-off.',
        code={'python': V1 / 'python', 'fortran': V1 / 'fortran', 'exercises': V1 / 'exercises'},
        books=[
            dict(key='notes', caption='Course notes', src=[V1 / 'docs/course/course.md'],
                 refs=V1 / 'docs/course/refs_numerov.py', cite=V1 / 'docs/course/cite.py', cite_kw={'further': True}),
            dict(key='solutions', caption='Worked solutions of the exercises', src=[V1 / 'docs/solutions/solutions.md'],
                 refs=V1 / 'docs/course/refs_numerov.py', cite=V1 / 'docs/course/cite.py',
                 cite_kw={'chapter_heading': 'References for this exercise', 'further': False}),
        ],
        lessons=[ROOT / 'lecture/Numerov/lessons/numerov-method.ipynb'],
        fortran_flags={'ex10_precision.F90': '-O2 -cpp -DWP=4'},
    ),
    dict(
        slug='special-functions', ns='special-functions', number='02',
        title='Special Functions of Mathematical Physics and the Numerov Method',
        short='Special Functions in Mathematical Physics',
        blurb='Laguerre, Legendre, cylindrical and spherical Bessel functions: recurrences and their stability, '
              'Gauss quadrature, Frobenius starts — hydrogen atom, rigid rotor, circular and spherical wells.',
        code={'python': V2 / 'python', 'fortran': V2 / 'fortran', 'exercises': V2 / 'exercises'},
        books=[
            dict(key='notes', caption='Course notes', src=[V2 / f'docs/part{i}.md' for i in range(6)],
                 refs=V2 / 'docs/refs.py', cite=V2 / 'docs/cite.py', cite_kw={}),
            dict(key='solutions', caption='Worked solutions of the exercises', src=[V2 / 'docs/solutions.md'],
                 refs=V2 / 'docs/refs.py', cite=V2 / 'docs/cite.py',
                 cite_kw={'chapter_heading': 'References for these solutions', 'further': False}),
        ],
        lessons=[], fortran_flags={},
    ),
    dict(
        slug='monte-carlo-deterministic-methods', ns='mc', number='03',
        title='Monte Carlo and Deterministic Methods',
        short='Monte Carlo and Deterministic Methods',
        blurb='Neutron transport by Monte Carlo and by deterministic solvers (S_N, diffusion, collision '
              'probabilities), resonance self-shielding, iterative methods, convergence theory, production codes '
              '— and the hydrogen atom by both families.',
        code={'code': MC / 'lecture_codes/code'},
        books=[
            dict(key='notes', caption='Lecture notes', src=[MC / 'manuscript/mc_course.md'], refs=None, cite=None, cite_kw={}),
            dict(key='exercise-set', caption='Exercise set with full solutions', src=[MC / 'manuscript/exercise_set.md'],
                 refs=None, cite=None, cite_kw={}),
            dict(key='ambe-case-study', caption='Case study 1: Am–Be source in a lead capsule (Geant4)',
                 src=[MC / 'manuscript/ambe_case_study.md'], refs=None, cite=None, cite_kw={}),
            dict(key='jezebel-case-study', caption='Case study 2: Jezebel with a detector (SCALE and Geant4)',
                 src=[MC / 'manuscript/jezebel_case_study.md'], refs=None, cite=None, cite_kw={}),
        ],
        lessons=[], fortran_flags={},
        norun_prefix='mc/code/prod/',
    ),
]

INTRO = {
    'numerov': 'Each problem is treated in the same order: physics and exact solution, numerical scheme, '
               'logic chart, Python 3 and Fortran 90 codes, results and verification, error analysis.',
    'special-functions': 'Each chapter: the function, the physics, the analytical scheme, logic charts, '
                         'Python 3 and Fortran 2008 codes, verification, convergence and exercises with answers.',
    'monte-carlo-deterministic-methods': 'Each chapter follows the same plan: (a) theory, (b) analytical scheme, '
                                         '(c) numerical scheme, (d) codes, (e) verification, (f) error and convergence, '
                                         '(g) known faults, (h) exercises with worked solutions in Appendix A.',
}

RUN_NOTE = ('```{admonition} Running the programs on these pages\n:class: tip\n'
            'Every program listing has a **▶ Run** button. **Python** runs inside your browser '
            '(Pyodide/WebAssembly with NumPy, SciPy, Matplotlib and mpmath — the first run downloads the '
            'interpreter, about 30 MB, and is cached afterwards). **Fortran** is compiled with gfortran and run '
            'on the public [Compiler Explorer](https://godbolt.org) service. Press **Edit** to change the code '
            'or the **arguments** field to change the parameters; **Download** gives the original file. '
            'The recorded output of the repository version is shown under each program for comparison.\n```\n')


# ------------------------------------------------------------------ helpers
def slugify(s, n=60):
    s = re.sub(r'\$[^$]*\$', lambda m: re.sub(r'[\\{}^_]', '', m.group(0)), s)
    s = s.lower().replace('ö', 'o').replace('ü', 'u').replace('ä', 'a')
    s = re.sub(r'[^a-z0-9]+', '-', s).strip('-')
    if len(s) > n:
        s = s[:n]
        s = s[:s.rfind('-')] if '-' in s[n // 2:] else s
    return s.strip('-') or 'section'


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def strip_front_matter(md):
    meta = {}
    m = re.match(r'^---\n(.*?)\n---\n', md, re.S)
    if m:
        for line in m.group(1).splitlines():
            if ':' in line:
                k, v = line.split(':', 1)
                meta[k.strip()] = v.strip().strip('"')
        md = md[m.end():]
    return md, meta


def copy_code(course):
    """Copy the course programs to docs/_static/code/<ns>/<name>/ (text files only)."""
    dest_root = CODE_OUT / course['ns']
    for name, src in course['code'].items():
        for f in src.rglob('*'):
            if not f.is_file() or any(p in ('__pycache__', '.ipynb_checkpoints') for p in f.parts):
                continue
            if f.suffix not in CODE_SUFFIXES and f.name != 'CMakeLists.txt':
                continue
            d = dest_root / name / f.relative_to(src)
            d.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, d)


def code_rel(course, abs_path):
    abs_path = abs_path.resolve()
    for name, src in course['code'].items():
        try:
            rel = abs_path.relative_to(src.resolve())
        except ValueError:
            continue
        return f"{course['ns']}/{name}/{rel.as_posix()}"
    raise FileNotFoundError(f'{abs_path} is not inside a code folder of {course["slug"]}')


def find_close(s, i, open_c, close_c):
    depth = 0
    for j in range(i, len(s)):
        if s[j] == open_c:
            depth += 1
        elif s[j] == close_c:
            depth -= 1
            if depth == 0:
                return j
    return -1


def convert_figures(md, src_dir, course, img_dir_rel):
    """Pandoc figures ![cap](path){width=..} -> MyST figure directives; copies the image."""
    out, i = [], 0
    while True:
        k = md.find('![', i)
        if k < 0:
            out.append(md[i:]); break
        line_start = md.rfind('\n', 0, k) + 1
        if md[line_start:k].strip():                 # inline image: leave as is
            out.append(md[i:k + 2]); i = k + 2; continue
        e = find_close(md, k + 1, '[', ']')
        if e < 0 or e + 1 >= len(md) or md[e + 1] != '(':
            out.append(md[i:k + 2]); i = k + 2; continue
        pe = md.find(')', e + 2)
        cap, path = md[k + 2:e], md[e + 2:pe].strip()
        j = pe + 1
        width = None
        m = re.match(r'\{([^}]*)\}', md[j:])
        if m:
            w = re.search(r'width\s*=\s*([0-9.]+%?)', m.group(1))
            width = w.group(1) if w else None
            j += m.end()
        img = (src_dir / path).resolve()
        if not img.is_file():
            print('  ! missing image', img)
            out.append(md[i:j]); i = j; continue
        name = f'{img.parent.name}-{img.name}'
        dest = DOCS / course['slug'] / '_img' / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(img, dest)
        alt = re.sub(r'[\$\\{}*_]', '', cap).replace('"', "'")[:180]
        block = f'```{{figure}} /{course["slug"]}/_img/{name}\n:alt: {alt}\n'
        if width:
            block += f':width: {width}\n'
        block += f':align: center\n\n{cap}\n```'
        out.append(md[i:k] + block)
        i = j
    return ''.join(out)


def convert_code(md, src_dir, course):
    def rep(m):
        lang, path = m.group(1), m.group(2)
        f = (src_dir / path).resolve()
        rel = code_rel(course, f)
        opts = [f':file: {rel}']
        if course.get('norun_prefix') and rel.startswith(course['norun_prefix']):
            opts.append(':norun:')
            lang = {'.py': 'python'}.get(f.suffix, 'text')
        if f.name in course.get('fortran_flags', {}):
            opts.append(f':flags: {course["fortran_flags"][f.name]}')
        return '```{runcode} ' + lang + '\n' + '\n'.join(opts) + '\n```'
    return re.sub(r'\{\{CODE:(\w+):([^}]+)\}\}', rep, md)


def tidy(md):
    md = re.sub(r'^(#+ .*?)\s*\{[-#.][^}]*\}\s*$', r'\1', md, flags=re.M)      # {-} {#id .cls}
    md = md.replace(r'\mspace{6mu}', r'\;')
    md = re.sub(r'^File: `[^`]+`\s*$', '', md, flags=re.M)

    # a "|" inside $...$ in a table row would split the cell -> \vert
    def table_row(m):
        return re.sub(r'(?<!\$)\$(?!\$)[^$]+\$',
                      lambda k: k.group(0).replace(r'\|', r'\Vert ').replace('|', r'\vert '), m.group(0))
    md = re.sub(r'^\|.*\|\s*$', table_row, md, flags=re.M)
    return md


def split_blocks(md, level):
    """Split at headings of the given level outside code fences -> [(title, body)], preamble."""
    mark = '#' * level + ' '
    parts, cur_title, cur = [], None, []
    pre = []
    fence = None
    for line in md.split('\n'):
        f = re.match(r'^(`{3,}|~{3,})', line)
        if f:
            if fence is None:
                fence = f.group(1)
            elif line.startswith(fence) and line.strip() == fence:
                fence = None
        if fence is None and line.startswith(mark):
            if cur_title is not None:
                parts.append((cur_title, '\n'.join(cur)))
            cur_title, cur = line[len(mark):].strip(), []
            continue
        (cur if cur_title is not None else pre).append(line)
    if cur_title is not None:
        parts.append((cur_title, '\n'.join(cur)))
    return '\n'.join(pre), parts


def demote(md):
    out, fence = [], None
    for line in md.split('\n'):
        f = re.match(r'^(`{3,}|~{3,})', line)
        if f:
            if fence is None:
                fence = f.group(1)
            elif line.strip() == fence:
                fence = None
        if fence is None and re.match(r'^#{3,} ', line):
            line = line[1:]
        out.append(line)
    return '\n'.join(out)


def is_refs(title):
    return title.lower().startswith('references for')


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = re.sub(r'\n{3,}', '\n\n', text).strip() + '\n'
    path.write_text(text)


# ------------------------------------------------------------------ course build
def build_book(course, book, nav):
    md = ''
    for src in book['src']:
        text, meta = strip_front_matter(src.read_text())
        md += text + '\n\n'
        book.setdefault('meta', meta or book.get('meta', {}))
    src_dir = book['src'][0].parent
    if book['refs']:
        refs = load_module(book['refs'], f'refs_{course["ns"]}_{book["key"]}').REFS
        cite = load_module(book['cite'], f'cite_{course["ns"]}_{book["key"]}')
        kw = dict(book['cite_kw'])
        if 'further' in kw and 'further' not in cite.process.__code__.co_varnames:
            kw.pop('further')
        md, _ = cite.process(md, refs, **kw)
    md = tidy(md)
    md = convert_code(md, src_dir, course)
    md = convert_figures(md, src_dir, course, '_img')

    _, chapters = split_blocks(md, 1)
    entries = []
    for ci, (ctitle, cbody) in enumerate(chapters, 1):
        prefix = f'{book["key"]}-' if len(course['books']) > 1 else ''
        cdir = f'{prefix}{ci:02d}-{slugify(ctitle, 40)}'
        intro, sections = split_blocks(cbody, 2)
        content_secs = [(t, b) for t, b in sections if not is_refs(t)]
        ref_secs = [(t, b) for t, b in sections if is_refs(t)]
        page = f'# {ctitle}\n\n{intro.strip()}\n\n'
        sub = []
        if content_secs:
            page += '```{toctree}\n:maxdepth: 1\n:titlesonly:\n\n'
            for si, (stitle, sbody) in enumerate(content_secs, 1):
                sname = f'{si:02d}-{slugify(re.sub(r"^(?:[A-C]\.)?[0-9][0-9.]*\s*(\([a-h]\)(–\([a-h]\))?)?\s*", "", stitle), 40)}'
                page += f'{sname}\n'
                write(DOCS / course['slug'] / cdir / f'{sname}.md', f'# {stitle}\n\n{demote(sbody)}')
                sub.append((stitle, f'{cdir}/{sname}.html'))
            page += '```\n\n'
        for rt, rb in ref_secs:
            page += f'## {rt}\n\n{demote(rb).strip()}\n\n'
        write(DOCS / course['slug'] / cdir / 'index.md', page)
        entries.append(f'{cdir}/index')
        nav.append(dict(book=book['caption'], title=ctitle, href=f'{cdir}/index.html', sections=sub))
    return entries


def build_lesson(course, nb_path):
    nb = json.loads(nb_path.read_text())
    session = slugify(nb_path.stem)
    out = []
    for c in nb['cells']:
        src = ''.join(c['source']) if isinstance(c['source'], list) else c['source']
        if c['cell_type'] == 'markdown':
            out.append(src)
        elif c['cell_type'] == 'code' and src.strip():
            out.append('```{runcode} python\n:session: ' + session + '\n\n' + src.rstrip() + '\n```')
    text = '\n\n'.join(out)
    if not text.lstrip().startswith('# '):
        text = f'# {nb_path.stem.replace("-", " ").title()}\n\n' + text
    title = re.match(r'#\s+(.*)', text.lstrip()).group(1)
    text = re.sub(r'^(#\s+.*)$', r'\1\n\n' + 'Interactive lesson: run the cells **in order** — they share their '
                  'variables like the cells of a Jupyter notebook.', text.lstrip(), count=1, flags=re.M)
    name = 'lesson-' + slugify(nb_path.stem)
    write(DOCS / course['slug'] / f'{name}.md', text)
    return name, title


def build_course(course):
    print('course', course['slug'])
    cdir = DOCS / course['slug']
    if cdir.exists():
        shutil.rmtree(cdir)
    copy_code(course)
    nav = []
    toc = []
    for book in course['books']:
        entries = build_book(course, book, nav)
        toc.append((book['caption'], entries))
    lessons = [build_lesson(course, nb) for nb in course['lessons']]
    meta = course['books'][0].get('meta', {})
    page = f'# {course["title"]}\n\n'
    if meta.get('subtitle'):
        page += f'*{meta["subtitle"]}*\n\n'
    page += INTRO.get(course['slug'], '') + '\n\n' + RUN_NOTE + '\n'
    for caption, entries in toc:
        page += f'```{{toctree}}\n:caption: {caption}\n:maxdepth: 2\n:titlesonly:\n\n' + '\n'.join(entries) + '\n```\n\n'
    if lessons:
        page += '```{toctree}\n:caption: Interactive lessons\n:maxdepth: 1\n\n' + '\n'.join(n for n, _ in lessons) + '\n```\n'
        for n, t in lessons:
            nav.append(dict(book='Interactive lessons', title=t, href=f'{n}.html', sections=[]))
    write(cdir / 'index.md', page)
    return nav


def build_root(navs):
    page = ('# Computational Physics\n\n'
            'Course notes on numerical methods for physics by **Mohamed Salem**: the Numerov method, the special '
            'functions of mathematical physics, and Monte Carlo and deterministic methods for particle transport. '
            'Every course is organised as *subjects* (parts and chapters) and *sub-subjects* (sections), '
            'and every program can be run directly from the page.\n\n' + RUN_NOTE + '\n')
    for c in COURSES:
        page += f'## {c["number"]} · [{c["short"]}]({c["slug"]}/index)\n\n{c["blurb"]}\n\n'
    page += '```{toctree}\n:hidden:\n:maxdepth: 1\n\n' + '\n'.join(f'{c["slug"]}/index' for c in COURSES) + '\n```\n'
    write(DOCS / 'index.md', page)


def build_landing(navs):
    """site/index.html -- the introduction page of the GitHub Pages site."""
    cards = []
    for c, nav in zip(COURSES, navs):
        items, book = [], None
        for n in nav:
            if n['book'] != book:
                book = n['book']
                items.append(f'<li class="book">{html.escape(book)}</li>')
            items.append(f'<li><a href="docs/{c["slug"]}/{n["href"]}">{html.escape(re.sub(r"[$]", "", n["title"]))}</a></li>')
        cards.append(f'''
    <section class="course">
      <div class="course-head">
        <span class="num">COURSE {c["number"]}</span>
        <h2><a href="docs/{c["slug"]}/index.html">{html.escape(c["short"])}</a></h2>
        <p>{html.escape(c["blurb"])}</p>
        <a class="open" href="docs/{c["slug"]}/index.html">Open the course →</a>
      </div>
      <details class="toc"><summary>Subjects ({sum(1 for n in nav)})</summary><ol>{"".join(items)}</ol></details>
    </section>''')
    page = f'''<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width,initial-scale=1">
  <title>Computational Physics — course notes</title>
  <meta name="description" content="Course notes on the Numerov method, special functions, and Monte Carlo and deterministic methods, with runnable Python and Fortran programs.">
  <style>
    * {{ box-sizing: border-box; }}
    body {{ margin: 0; font-family: system-ui, -apple-system, "Segoe UI", Roboto, Arial, sans-serif; background: #fbfcfb; color: #25485a; line-height: 1.55; }}
    a {{ color: #31556a; }}
    .hero {{ max-width: 1100px; margin: 0 auto; padding: 72px 24px 32px; }}
    .kicker {{ font: 11px ui-monospace, monospace; letter-spacing: .14em; color: #967354; text-transform: uppercase; margin: 0 0 14px; }}
    .hero h1 {{ font-size: clamp(32px, 5vw, 46px); line-height: 1.1; color: #183c50; margin: 0 0 18px; letter-spacing: -.015em; }}
    .lead {{ font-size: 18px; color: #5b7078; max-width: 68ch; margin: 0 0 14px; }}
    .how {{ max-width: 1100px; margin: 0 auto; padding: 0 24px 28px; display: grid; gap: 14px; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); }}
    .how div {{ background: #fff; border: 1px solid #e3e8e4; border-radius: 8px; padding: 16px 18px; font-size: 14px; color: #5b7078; }}
    .how b {{ display: block; color: #183c50; margin-bottom: 4px; }}
    .courses {{ max-width: 1100px; margin: 0 auto; padding: 0 24px 56px; display: grid; gap: 20px; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); align-items: start; }}
    .course {{ background: #fff; border: 1px solid #e3e8e4; border-radius: 8px; }}
    .course:hover {{ border-color: #b17d52; }}
    .course-head {{ padding: 24px 26px 14px; }}
    .num {{ font: 11px ui-monospace, monospace; letter-spacing: .12em; color: #967354; }}
    .course h2 {{ font-size: 21px; margin: 8px 0 10px; }}
    .course h2 a {{ color: #183c50; text-decoration: none; }}
    .course p {{ font-size: 14px; color: #5b7078; margin: 0 0 12px; }}
    .open {{ font-size: 14px; font-weight: 700; color: #b17d52; text-decoration: none; }}
    .toc {{ border-top: 1px solid #eef1ee; padding: 10px 26px 16px; font-size: 14px; }}
    .toc summary {{ cursor: pointer; color: #31556a; font-weight: 600; }}
    .toc ol {{ margin: 8px 0 0; padding-left: 18px; }}
    .toc li {{ margin: 3px 0; }}
    .toc li.book {{ list-style: none; margin: 10px 0 2px -18px; font: 11px ui-monospace, monospace; letter-spacing: .1em; text-transform: uppercase; color: #967354; }}
    footer {{ max-width: 1100px; margin: 0 auto; padding: 24px; border-top: 1px solid #e3e8e4; font: 12px ui-monospace, monospace; color: #7a8a92; }}
  </style>
</head>
<body>
  <section class="hero">
    <p class="kicker">Computational physics · course notes</p>
    <h1>Numerical methods for physics, with programs you can run on the page.</h1>
    <p class="lead">Three PhD-level courses: the Numerov method for the Schrödinger equation, the special functions of
    mathematical physics, and Monte Carlo and deterministic methods for particle transport. Each is organised in subjects
    (parts and chapters) and sub-subjects (sections), with derivations, logic charts, verification and convergence studies.</p>
    <p class="lead"><a href="docs/index.html">Read the notes →</a></p>
  </section>
  <div class="how">
    <div><b>Theory first</b>Physics, exact solutions and the analytical scheme are derived before any code is written.</div>
    <div><b>Python in the browser</b>Press ▶ Run under any Python listing: it runs locally with Pyodide (NumPy, SciPy, Matplotlib).</div>
    <div><b>Fortran on Compiler Explorer</b>Fortran listings are compiled with gfortran and executed on godbolt.org.</div>
    <div><b>Verified</b>Python and Fortran give the same numbers; every table is checked against exact results.</div>
  </div>
  <div class="courses">{"".join(cards)}
  </div>
  <footer>
    Mohamed Salem · <a href="{REPO_URL}">source on GitHub</a> · <a href="docs/index.html">all course notes</a>
  </footer>
</body>
</html>
'''
    SITE.mkdir(exist_ok=True)
    (SITE / 'index.html').write_text(page)
    (SITE / '.nojekyll').touch()


def main():
    if CODE_OUT.exists():
        shutil.rmtree(CODE_OUT)
    navs = [build_course(c) for c in COURSES]
    build_root(navs)
    build_landing(navs)
    print('done')


if __name__ == '__main__':
    sys.exit(main())
