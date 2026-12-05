#!/usr/bin/env python3
"""Build complete course-book HTML pages from lecture manuscripts or PDFs."""
from __future__ import annotations
import html, json, re, shutil
from collections import defaultdict
from pathlib import Path
import pymupdf as fitz
import mistune

ROOT = Path(__file__).resolve().parents[1]
LECTURE, SITE = ROOT / "lecture", ROOT / "site"
COURSE_OUT, FILES_OUT = SITE / "course", SITE / "files"
ASSET_OUT = SITE / "assets" / "course-books"
BASE = "/computational_physics-course"
MD = mistune.create_markdown(plugins=["table", "strikethrough"])
MATH_RE = re.compile(r"(\\\[.*?\\\]|\\\(.*?\\\)|\$\$.*?\$\$|\$(?!\$)[^\n$]+\$)", re.S)
IMAGE_RE = re.compile(r"!\[([^\]]*)\]\(([^)]+)\)(?:\{[^}]*\})?")
HEADING_RE = re.compile(r"<h([2-6])>(.*?)</h\1>", re.S)
SKIP = {"solutions", "solution", "answers", "answer-keys", "references", "__pycache__", ".ipynb_checkpoints"}
SKIP_PY = {"build.py", "cite.py", "style.py", "refs.py", "make_illustrations.py"}

def slugify(s):
    s = s.replace("Methodds", "Methods")
    s = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", s)
    return re.sub(r"[^A-Za-z0-9]+", "-", s).strip("-").lower()

def cell_source(cell):
    value = cell.get("source", "")
    return "".join(value) if isinstance(value, list) else value

def render_md(text, source_path, course, slug, heading_shift=1):
    text = re.sub(r"\A---\s*\n.*?\n---\s*\n", "", text, flags=re.S)
    if heading_shift:
        text = re.sub(r"^(#{1,5})\s+", lambda m: "#" * min(6, len(m.group(1)) + heading_shift) + " ", text, flags=re.M)
    def image_rewrite(match):
        alt, raw = match.group(1), match.group(2).strip()
        if re.match(r"^(https?:|data:|/)", raw):
            return match.group(0)
        raw_path = raw.split("#", 1)[0].split(" ", 1)[0]
        candidate = (source_path.parent / raw_path).resolve()
        try:
            rel = candidate.relative_to(course.resolve())
        except ValueError:
            return match.group(0)
        if not candidate.is_file():
            return match.group(0)
        target = ASSET_OUT / slug / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(candidate, target)
        return f"![{alt}]({BASE}/assets/course-books/{slug}/{rel.as_posix()})"
    text = IMAGE_RE.sub(image_rewrite, text)
    saved = []
    def hold(match):
        token = f"MATHBLOCKTOKEN{len(saved)}END"
        saved.append((token, match.group(0)))
        return token
    rendered = MD(MATH_RE.sub(hold, text))
    for token, expression in saved:
        rendered = rendered.replace(token, expression)
    return rendered

def editorial_files(course):
    files = []
    for p in course.rglob("*.md"):
        parts = {x.lower() for x in p.relative_to(course).parts}
        if parts & SKIP or "docs" not in parts or p.name.lower() in {"readme.md", "solutions.md", "build.md", "style.md"}:
            continue
        files.append(p)
    full = [p for p in files if p.name == "course.md"]
    if full:
        return sorted(full)
    parts = [p for p in files if re.fullmatch(r"part\d+\.md", p.name.lower())]
    if parts:
        return sorted(parts, key=lambda p: int(re.search(r"\d+", p.stem).group()))
    return sorted(files)

def render_editorial(course, slug):
    sources = editorial_files(course)
    if not sources:
        return ""
    return "\n".join(render_md(p.read_text(encoding="utf-8"), p, course, slug, 1) for p in sources)

def pdf_text_html(text):
    text = text.replace("\x00", "").replace("\ufeff", "")
    lines = [re.sub(r"\s+", " ", x).strip() for x in text.splitlines()]
    paragraphs, current = [], []
    for line in lines:
        if not line:
            if current:
                paragraphs.append(" ".join(current)); current = []
        elif current and current[-1].endswith("-"):
            current[-1] = current[-1][:-1] + line
        else:
            current.append(line)
    if current:
        paragraphs.append(" ".join(current))
    return "".join(f"<p>{html.escape(x)}</p>" for x in paragraphs if x)

def pdf_figures(doc, page, page_no, slug, stem):
    folder = ASSET_OUT / slug / "pdf-figures" / slugify(stem)
    folder.mkdir(parents=True, exist_ok=True)
    result, seen = [], set()
    try:
        infos = page.get_image_info(xrefs=True)
    except Exception:
        infos = []
    for info in infos:
        rect = fitz.Rect(info.get("bbox", (0, 0, 0, 0)))
        if rect.width < 65 or rect.height < 45 or rect.get_area() < 3500:
            continue
        xref = int(info.get("xref") or 0)
        if xref and xref in seen:
            continue
        if xref:
            seen.add(xref)
            try:
                image = doc.extract_image(xref)
                ext, data = image.get("ext", "png"), image["image"]
                name = f"page-{page_no:03d}-figure-{len(result)+1:02d}.{ext}"
                (folder / name).write_bytes(data)
            except Exception:
                continue
        else:
            name = f"page-{page_no:03d}-figure-{len(result)+1:02d}.png"
            page.get_pixmap(matrix=fitz.Matrix(1.5, 1.5), clip=rect, alpha=False).save(folder / name)
        url = f"{BASE}/assets/course-books/{slug}/pdf-figures/{slugify(stem)}/{name}"
        result.append(f'<figure class="lecture-figure"><img loading="lazy" src="{url}" alt="Figure from PDF page {page_no}"><figcaption>Figure extracted from the lecture PDF · page {page_no}</figcaption></figure>')
    # Crop substantial vector drawings (plots and schematic diagrams).
    try:
        drawings = page.get_drawings()
    except Exception:
        drawings = []
    boxes = []
    for drawing in drawings:
        rect = fitz.Rect(drawing.get("rect", (0, 0, 0, 0)))
        if rect.width >= 115 and rect.height >= 75 and rect.width < page.rect.width*.92 and rect.height < page.rect.height*.92:
            if not any((rect & old).get_area()/max(1, min(rect.get_area(), old.get_area())) > .78 for old in boxes):
                boxes.append(rect)
    for rect in boxes[:5]:
        name = f"page-{page_no:03d}-diagram-{len(result)+1:02d}.png"
        try:
            page.get_pixmap(matrix=fitz.Matrix(1.4, 1.4), clip=rect, alpha=False).save(folder / name)
            url = f"{BASE}/assets/course-books/{slug}/pdf-figures/{slugify(stem)}/{name}"
            result.append(f'<figure class="lecture-figure"><img loading="lazy" src="{url}" alt="Diagram from PDF page {page_no}"><figcaption>Diagram extracted from the lecture PDF · page {page_no}</figcaption></figure>')
        except Exception:
            pass
    return "".join(result)

def render_pdf(course, slug):
    pdfs = [p for p in sorted(course.glob("*.pdf")) if not any(x in p.stem.lower() for x in ("solution", "answer", "exercise_full"))]
    if not pdfs:
        return '<p class="notice">No authored lecture manuscript or primary PDF was found.</p>'
    output = []
    for pdf in pdfs:
        doc = fitz.open(pdf)
        outline = defaultdict(list)
        for item in doc.get_toc():
            if len(item) >= 3:
                outline[max(1, int(item[2]))].append((int(item[0]), str(item[1])))
        output.append(f"<h2>{html.escape(pdf.stem.replace('_', ' '))}</h2>")
        for page_no, page in enumerate(doc, 1):
            raw = page.get_text("text", sort=True)
            headings = outline.get(page_no, [])
            if headings:
                for level, label in headings:
                    h = min(5, max(3, level + 2))
                    output.append(f"<h{h}>{html.escape(label)}</h{h}>")
            else:
                first = next((x.strip() for x in raw.splitlines() if x.strip()), f"Page {page_no}")
                output.append(f"<h3>{html.escape(first[:110])}</h3>")
            if raw.strip():
                output.append(pdf_text_html(raw))
                # Preserve the PDF layout for equations whose superscripts,
                # matrices or alignment cannot be represented by plain text.
                if re.search(r"[∫Σψμ∂νσλΔΩ±≤≥√παβγφθω∞]|\\b(k_eff|keff|eigenvalue)\\b", raw, re.I):
                    folder = ASSET_OUT / slug / "equation-pages" / slugify(pdf.stem)
                    folder.mkdir(parents=True, exist_ok=True)
                    name = f"page-{page_no:03d}.png"
                    page.get_pixmap(matrix=fitz.Matrix(1.2, 1.2), alpha=False).save(folder / name)
                    url = f"{BASE}/assets/course-books/{slug}/equation-pages/{slugify(pdf.stem)}/{name}"
                    output.append(f'<details class="source-page"><summary>View original PDF page {page_no} (equation layout)</summary><img loading="lazy" src="{url}" alt="Original PDF page {page_no}"></details>')
            else:
                folder = ASSET_OUT / slug / "scanned-pages" / slugify(pdf.stem)
                folder.mkdir(parents=True, exist_ok=True)
                name = f"page-{page_no:03d}.png"
                page.get_pixmap(matrix=fitz.Matrix(1.35, 1.35), alpha=False).save(folder / name)
                url = f"{BASE}/assets/course-books/{slug}/scanned-pages/{slugify(pdf.stem)}/{name}"
                output.append(f'<figure class="lecture-figure"><img loading="lazy" src="{url}" alt="Scanned PDF page {page_no}"><figcaption>Original scanned lecture page {page_no}</figcaption></figure>')
            output.append(pdf_figures(doc, page, page_no, slug, pdf.stem))
        doc.close()
    return "\n".join(output)

def notebooks(course):
    return sorted(p for p in course.rglob("*.ipynb") if not ({x.lower() for x in p.relative_to(course).parts} & SKIP))

def code_cell(source, label):
    return (f'<section class="code-cell"><header><span>{html.escape(label)}</span>'
            f'<button type="button" onclick="runCell(this)">Run cell ▶</button></header>'
            f'<textarea spellcheck="false" aria-label="Editable Python code">{html.escape(source)}</textarea>'
            f'<pre class="cell-output">Run this cell to see output.</pre></section>')

def render_notebooks(course, slug):
    chunks = []
    for path in notebooks(course):
        data = json.loads(path.read_text(encoding="utf-8"))
        chunks.append(f"<h3>{html.escape(path.stem.replace('_',' ').title())}</h3>")
        for cell in data.get("cells", []):
            source = cell_source(cell)
            if cell.get("cell_type") == "markdown" and source.strip():
                chunks.append(render_md(source, path, course, slug, 2))
            elif cell.get("cell_type") == "code" and source.strip():
                chunks.append(code_cell(source, path.relative_to(course).as_posix()))
    return "\n".join(chunks)

def code_sources(course):
    roots = [p for p in course.iterdir() if p.is_dir() and (p.name.endswith("_codes") or p.name == "lecture_codes")]
    found = []
    for root in roots:
        for p in sorted(root.rglob("*.py")):
            parts = {x.lower() for x in p.relative_to(root).parts}
            if parts & SKIP or p.name in SKIP_PY or p.name.startswith("test_"):
                continue
            found.append(p)
    for p in sorted(course.glob("lessons/*.py")):
        if p.name not in {"mc_keff.py", "rng.py"} and not p.name.startswith("_"):
            found.append(p)
    return found

def render_code_library(course, slug):
    chunks, manifest = [], []
    for p in code_sources(course):
        rel = p.relative_to(course)
        staged = FILES_OUT / slug / rel
        staged.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, staged)
        url = f"{BASE}/files/{slug}/{rel.as_posix()}"
        manifest.append({"path": rel.as_posix(), "url": url})
        chunks.extend([f"<h3>{html.escape(rel.as_posix())}</h3>", code_cell(p.read_text(encoding="utf-8", errors="replace"), rel.as_posix())])
    return ("\n".join(chunks) if chunks else '<p class="notice">No Python source files were found.</p>'), manifest

def add_ids_and_toc(content):
    used, entries = set(), []
    def add(match):
        level, label = int(match.group(1)), match.group(2)
        plain = html.unescape(re.sub(r"<[^>]+>", "", label))
        base = re.sub(r"[^a-z0-9]+", "-", plain.lower()).strip("-") or "section"
        ident, n = base, 2
        while ident in used:
            ident, n = f"{base}-{n}", n+1
        used.add(ident); entries.append({"level": level, "id": ident, "label": plain})
        return f'<h{level} id="{ident}">{label}</h{level}>'
    content = HEADING_RE.sub(add, content)
    root, stack = [], [(1, root := [])]
    for item in entries:
        while stack[-1][0] >= item["level"]:
            stack.pop()
        node = {"item": item, "children": []}
        stack[-1][1].append(node)
        stack.append((item["level"], node["children"]))
    def render(nodes):
        return "<ol>" + "".join(f'<li><a href="#{n["item"]["id"]}">{html.escape(n["item"]["label"])}</a>{render(n["children"]) if n["children"] else ""}</li>' for n in nodes) + "</ol>"
    return content, render(root)

def build_page(course, slug, title, description):
    theory = render_editorial(course, slug)
    if not theory.strip():
        theory = render_pdf(course, slug)
    if not theory.strip():
        theory = '<p class="notice">No lecture content was available for this course.</p>'
    lessons = render_notebooks(course, slug)
    code_html, manifest = render_code_library(course, slug)
    body = (
        '<section id="lecture-theory"><h2>Lecture theory</h2><p class="section-intro">The lecture theory, mathematical development and method illustrations come first. Figures are retained from the authored manuscript or extracted from the original PDF.</p>'
        + theory + '</section>'
        '<section id="interactive-lessons"><h2>Interactive lessons</h2><p class="section-intro">After studying the theory, edit and execute the lesson cells here. Python loads only when you run a cell.</p>'
        + (lessons or '<p class="notice">No notebook lessons are authored yet; use the interactive code library below.</p>') + '</section>'
        '<section id="python-library"><h2>Interactive Python code library</h2><p class="section-intro">Course Python programs are editable and runnable. Local Python modules are staged for imports; system-level or unsupported package requirements will be reported by the cell.</p>'
        + code_html + '</section>'
    )
    body, toc = add_ids_and_toc(body)
    manifest_json = json.dumps(manifest, ensure_ascii=False)
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)} | Computational Physics</title>
<link rel="stylesheet" href="{BASE}/assets/css/site.css"><link rel="stylesheet" href="{BASE}/assets/css/course-editorial.css">
<script>window.MathJax={{tex:{{inlineMath:[['\\\\(','\\\\)'],['$','$']],displayMath:[['\\\\[','\\\\]'],['$$','$$']]}},svg:{{fontCache:'global'}}}};</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>
<style>
:root{{--ink:#203746;--muted:#62747b;--line:#dce4df;--accent:#b17d52}}
*{{box-sizing:border-box}}body{{background:#fbfcf9;color:var(--ink)}}
.book-top{{border-bottom:1px solid var(--line);padding:15px 28px;display:flex;gap:24px;background:#fff}}
.book-top a{{color:#244457;text-decoration:none;font-size:12px;font-weight:700}}
.book-layout{{max-width:1460px;margin:auto;padding:42px 30px 100px;display:grid;grid-template-columns:minmax(0,1fr) 285px;gap:52px;align-items:start}}
.book-main{{min-width:0;max-width:940px}}.book-title{{font:700 clamp(34px,5vw,54px)/1.1 Manrope,Arial,sans-serif;letter-spacing:-.04em;margin:0 0 14px;color:#1b3442}}
.book-subtitle{{color:var(--muted);font-size:15px;line-height:1.7;max-width:760px;margin:0 0 38px}}
.book-main h2{{font:700 28px/1.25 Manrope,Arial,sans-serif;color:#203a49;margin:54px 0 20px;padding-top:22px;border-top:1px solid var(--line);scroll-margin-top:25px}}
.book-main h3{{font:700 20px/1.35 Manrope,Arial,sans-serif;color:#28485a;margin:34px 0 13px;scroll-margin-top:25px}}
.book-main h4,.book-main h5,.book-main h6{{font-weight:700;color:#345263;margin:24px 0 10px;scroll-margin-top:25px}}
.book-main p,.book-main li{{font:15px/1.85 Georgia,serif;color:#344953}}.book-main ul,.book-main ol{{padding-left:26px}}
.book-main table{{border-collapse:collapse;width:100%;display:block;overflow-x:auto;margin:20px 0;font-size:13px}}.book-main th,.book-main td{{border:1px solid var(--line);padding:9px 11px;text-align:left}}.book-main th{{background:#edf2ef}}
.book-main blockquote{{border-left:3px solid var(--accent);margin:22px 0;padding:4px 18px;background:#f1f3ee}}
.book-main pre{{overflow:auto;background:#182f3d;color:#e9f0ed;padding:16px}}.book-main code{{font-family:ui-monospace,monospace;font-size:.9em}}
.book-main mjx-container[display=true]{{max-width:100%;overflow-x:auto;overflow-y:hidden;padding:5px 0}}
 .source-page{{margin:16px 0 26px;padding:10px 14px;background:#f0f3ef;border:1px solid var(--line)}}.source-page summary{{cursor:pointer;font:12px ui-monospace,monospace;color:#596e76}}.source-page img{{display:block;max-width:100%;height:auto;margin:14px auto}}
.lecture-figure{{margin:26px auto 34px;text-align:center;max-width:100%}}.lecture-figure img{{max-width:100%;height:auto;max-height:680px;object-fit:contain;background:#fff}}.lecture-figure figcaption{{font:11px/1.5 ui-monospace,monospace;color:var(--muted);margin-top:8px}}
.book-toc{{position:sticky;top:22px;max-height:calc(100vh - 44px);overflow:auto;border-left:1px solid var(--line);padding:8px 0 12px 20px}}
.book-toc h2{{font:700 12px/1.4 ui-monospace,monospace;letter-spacing:.12em;text-transform:uppercase;margin:0 0 15px;color:#8a694e}}
.book-toc ol{{list-style:none;margin:0;padding:0 0 0 13px}}.book-toc>ol{{padding-left:0}}.book-toc li{{margin:7px 0}}
.book-toc a{{font:12px/1.5 Manrope,Arial,sans-serif;color:#596e76;text-decoration:none;display:block}}.book-toc a:hover{{color:#a56f43}}
.section-intro{{font:14px/1.7 Manrope,Arial,sans-serif!important;color:var(--muted)!important;background:#f0f3ef;padding:13px 16px;border-left:3px solid var(--accent);margin:12px 0 28px}}
.notice{{padding:15px;background:#f3f1eb;border-left:3px solid var(--accent)}}
.code-cell{{margin:18px 0 32px;border:1px solid #d8e1dc;background:#fff}}.code-cell header{{display:flex;justify-content:space-between;align-items:center;gap:12px;padding:10px 13px;background:#edf1ed;color:#5d7178;font:10px/1.4 ui-monospace,monospace;overflow-wrap:anywhere}}
.code-cell button{{flex-shrink:0;border:0;background:#c58f60;color:#172b3a;padding:8px 12px;font-weight:bold;cursor:pointer}}
.code-cell textarea{{display:block;width:100%;min-height:150px;resize:vertical;box-sizing:border-box;padding:15px;background:#172b3a;color:#eaf1ee;border:0;border-top:1px solid #d9e1dc;font:12px/1.65 ui-monospace,monospace;white-space:pre;overflow:auto}}
.cell-output{{margin:0;padding:13px 15px;min-height:36px;white-space:pre-wrap;overflow:auto;background:#f6f7f4;color:#314650;font:12px/1.6 ui-monospace,monospace;border-top:1px solid #e0e6e2}}
.cell-output img{{display:block;max-width:100%;height:auto;margin:12px auto}}
@media(max-width:950px){{.book-layout{{grid-template-columns:minmax(0,1fr);gap:25px}}.book-toc{{position:relative;top:auto;max-height:360px;order:-1;border:1px solid var(--line);padding:16px 18px;background:#fff}}}}
@media(max-width:600px){{.book-layout{{padding:28px 17px 65px}}.book-top{{padding:13px 17px}}.book-main h2{{font-size:24px}}}}
</style></head><body class="course-editorial">
<header class="book-top"><a href="{BASE}/">∇ &nbsp; COMPUTATIONAL PHYSICS</a><a href="{BASE}/course/">All courses</a><a href="{BASE}/lab/">JupyterLite workspace ↗</a></header>
<div class="book-layout"><main class="book-main"><h1 class="book-title">{html.escape(title)}</h1>
<p class="book-subtitle">{html.escape(description)} The lecture text comes first, followed by browser-based computational work.</p>{body}</main>
<aside class="book-toc"><h2>Contents</h2>{toc or '<p>No section headings found.</p>'}</aside></div>
<script>
const moduleManifest={manifest_json};
let pyodide=null,loading=null;
async function ensurePython(){{
 if(pyodide)return pyodide;if(loading)return loading;
 loading=(async()=>{{
  if(!window.loadPyodide)await new Promise((resolve,reject)=>{{
   const script=document.createElement('script');script.src='https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.js';
   script.onload=resolve;script.onerror=()=>reject(Error('Could not download Pyodide'));document.head.appendChild(script);
  }});
  pyodide=await loadPyodide();
  for(const item of moduleManifest){{
   const response=await fetch(item.url);if(!response.ok)continue;
   const path='/workspace/'+item.path;pyodide.FS.mkdirTree(path.slice(0,path.lastIndexOf('/')));
   pyodide.FS.writeFile(path,new Uint8Array(await response.arrayBuffer()));
  }}
  const dirs=[...new Set(moduleManifest.map(x=>'/workspace/'+x.path.split('/').slice(0,-1).join('/')))];
  pyodide.globals.set('__course_paths',dirs);
  await pyodide.runPythonAsync("import sys; sys.path[:0] = __course_paths");
  return pyodide;
 }})();return loading;
}}
async function runCell(button){{
 const cell=button.closest('.code-cell'),code=cell.querySelector('textarea').value,out=cell.querySelector('.cell-output');
 button.disabled=true;out.textContent='Preparing browser Python…';
 try{{
  const p=await ensurePython();await p.loadPackagesFromImports(code);
  p.globals.set('__course_code',code);
  p.globals.set('__course_file','/workspace/'+(cell.querySelector('header span').textContent||'interactive-cell'));
  const pyProgram=[
   "import io, contextlib, json, base64",
   "_stdout, _stderr, _figures = io.StringIO(), io.StringIO(), []",
   "__file__ = __course_file",
   "with contextlib.redirect_stdout(_stdout), contextlib.redirect_stderr(_stderr):",
   "    exec(compile(__course_code, __file__, 'exec'), globals())",
   "try:",
   "    import matplotlib.pyplot as _plt",
   "    for _n in _plt.get_fignums():",
   "        _b=io.BytesIO(); _plt.figure(_n).savefig(_b,format='png',dpi=130,bbox_inches='tight')",
   "        _figures.append(base64.b64encode(_b.getvalue()).decode('ascii'))",
   "    _plt.close('all')",
   "except ImportError: pass",
   "json.dumps({{'stdout':_stdout.getvalue(),'stderr':_stderr.getvalue(),'figures':_figures}})"
  ].join("\n");
  const raw=await p.runPythonAsync(pyProgram),data=JSON.parse(raw);out.replaceChildren();
  const message=(data.stdout||'')+(data.stderr||'');if(message)out.append(document.createTextNode(message));
  for(const figure of data.figures||[]){{const img=document.createElement('img');img.alt='Python output figure';img.src='data:image/png;base64,'+figure;out.append(img);}}
  if(!message&&!(data.figures||[]).length)out.textContent='Cell completed without printed output.';
 }}catch(error){{out.textContent='Execution error: '+(error.message||String(error));}}
 finally{{button.disabled=false;}}
}}
</script></body></html>"""
    target = COURSE_OUT / f"{slug}.html"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(page, encoding="utf-8")
    print(f"Published course book {target.relative_to(SITE)}")

def main():
    info = {
      "Numerov": ("Numerov Method and Quantum Problems", "Numerical integration of second-order differential equations, quantum bound states, scattering, convergence and stability."),
      "Special_Functions": ("Special Functions in Mathematical Physics", "Laguerre, Legendre, cylindrical Bessel and spherical Bessel functions, with computational examples and Schrödinger applications."),
      "MonteCarlo_Deterministic_Methodds": ("Monte Carlo and Deterministic Methods", "Monte Carlo transport, deterministic methods, neutron criticality, numerical algorithms and computational studies."),
    }
    for course in sorted(p for p in LECTURE.iterdir() if p.is_dir() and p.name != "references"):
        slug = slugify(course.name)
        title, description = info.get(course.name, (course.name.replace("_", " ").title(), "Lecture theory, figures and interactive computational methods."))
        build_page(course, slug, title, description)

if __name__ == "__main__":
    main()
