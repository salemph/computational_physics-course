#!/usr/bin/env python3
"""Publish notebook sources as HTML lessons with editable, in-browser Pyodide cells."""
import html, json, re
from pathlib import Path
import mistune

ROOT = Path(__file__).resolve().parents[1]
LECTURE, SITE = ROOT / "lecture", ROOT / "site"
BASE = "/computational_physics-course"
md = mistune.create_markdown(plugins=["table", "strikethrough"])
MATH_RE = re.compile(r"(\\\\\[.*?\\\\\]|\\\\\(.*?\\\\\))", re.DOTALL)

def render_markdown(text):
    """Protect MathJax delimiters from Markdown backslash-escape rules."""
    saved = []
    def hold(match):
        token = f"MATHBLOCKTOKEN{len(saved)}END"
        saved.append((token, match.group(0)))
        return token
    rendered = md(MATH_RE.sub(hold, text))
    for token, expression in saved:
        rendered = rendered.replace(token, expression)
    return rendered

def slug(course):
    name = course.name.replace("Methodds", "Methods")
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", name)
    return re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()

def source(cell):
    value = cell.get("source", "")
    return "".join(value) if isinstance(value, list) else value

def render(course, notebook_path):
    course_slug = slug(course)
    relative = notebook_path.relative_to(course)
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    title = notebook_path.stem.replace("_", " ").title()
    match = re.match(r"^(\d+)", notebook_path.stem)
    number = f"{int(match.group(1)):02d}" if match else "01"
    cells, index = [], 0
    for cell in notebook.get("cells", []):
        text = source(cell)
        if cell.get("cell_type") == "markdown":
            if text.strip():
                cells.append('<section class="prose">' + render_markdown(text) + '</section>')
        elif cell.get("cell_type") == "code":
            index += 1
            cells.append(
                f'<section class="cell"><header>PYTHON · CELL {index:02d}'
                f'<button onclick="runCell(this)">Run cell ▶</button></header>'
                f'<textarea spellcheck="false" aria-label="Editable Python cell {index}">{html.escape(text)}</textarea>'
                f'<pre class="output">Run this cell to see its output.</pre></section>'
            )
    dep_paths = list(notebook_path.parent.glob("*.py"))
    if course.name == "MonteCarlo_Deterministic_Methodds":
        engine = course / "lecture_codes" / "code" / "mc"
        dep_paths += [engine / "mc_keff.py", engine / "rng.py"]
    deps = {}
    for dep in dep_paths:
        if dep.is_file():
            deps[dep.name] = f"{BASE}/files/{course_slug}/{relative.parent.as_posix()}/{dep.name}"
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)} | Computational Physics</title>
<link rel="stylesheet" href="{BASE}/assets/css/site.css"><link rel="stylesheet" href="{BASE}/assets/css/course-editorial.css">
<script>window.MathJax={{tex:{{inlineMath:[['\\\\(','\\\\)']],displayMath:[['\\\\[','\\\\]']]}},svg:{{fontCache:'global'}}}};</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>

<style>
.lesson{{max-width:980px;margin:auto;padding:46px 26px 90px}}.kicker{{font:10px monospace;letter-spacing:.13em;color:#a16f48}}
h1{{font:700 clamp(34px,5vw,56px)/1.12 Manrope,sans-serif;color:#192f3d;letter-spacing:-.04em}}
.prose{{margin:28px 0;color:#344953;font-size:15px;line-height:1.85}}.prose h1,.prose h2,.prose h3{{font-family:Manrope,sans-serif;color:#1c3442;line-height:1.25;margin:34px 0 12px}}
.prose pre{{overflow:auto;padding:15px;background:#172b3a;color:#eaf1ee}}.prose code{{font-family:monospace}}.prose mjx-container[display=true]{{overflow-x:auto}}
.runtime{{padding:12px 15px;margin:22px 0 32px;background:#e9eeea;border-left:3px solid #b47d4e;color:#52636b;font-size:12px}}
.cell{{margin:24px 0 32px;border:1px solid #d9e1dc;background:#fff}}.cell header{{display:flex;justify-content:space-between;align-items:center;padding:10px 14px;background:#edf1ed;color:#64747a;font:10px monospace;letter-spacing:.08em}}
.cell button{{border:0;background:#c58f60;color:#172b3a;padding:8px 12px;font-weight:bold;cursor:pointer}}
.cell textarea{{display:block;width:100%;min-height:110px;resize:vertical;box-sizing:border-box;padding:16px;background:#172b3a;color:#eaf1ee;border:0;border-top:1px solid #d9e1dc;font:12px/1.65 monospace;white-space:pre;overflow:auto}}
.output{{margin:0;padding:14px 16px;min-height:35px;white-space:pre-wrap;overflow:auto;background:#f6f7f4;color:#314650;font:12px/1.6 monospace;border-top:1px solid #e0e6e2}}
.output img{{display:block;max-width:100%;height:auto;margin:12px auto}}.actions{{display:flex;gap:12px;flex-wrap:wrap;margin:24px 0}}.actions a,.actions button{{padding:11px 15px;background:#1b3545;color:white;font-size:12px;font-weight:bold;text-decoration:none;border:0;cursor:pointer}}
@media(max-width:600px){{.lesson{{padding:32px 18px 60px}}}}
</style></head><body class="course-editorial course-{course_slug}">
<header class="header"><div class="nav"><a class="brand" href="{BASE}/"><span class="brand-mark">∇</span> COMPUTATIONAL PHYSICS</a><nav class="links"><a href="{BASE}/course/{course_slug}.html">Course overview</a><a href="{BASE}/lab/">JupyterLite</a></nav></div></header>
<main class="lesson"><div class="kicker">{course_slug.upper()} / LESSON {number}</div><h1>{html.escape(title)}</h1>
<p>Read the lesson and run or edit its Python cells on this page. Code executes locally in your browser using Pyodide.</p>
<div class="actions"><button onclick="runAll()">Run all cells ▶</button><a href="{BASE}/course/{course_slug}.html">← Course overview</a><a href="{BASE}/lab/index.html?path={course_slug}/{relative.as_posix()}">Open JupyterLite notebook ↗</a></div>
<div class="runtime" id="runtime">Python is not loaded yet. Select “Run cell” to start the browser runtime.</div>
{''.join(cells)}
</main>
<script>
const deps={json.dumps(deps)};
let pyodide=null, loading=null;
async function runtime(){{
 if(pyodide)return pyodide;if(loading)return loading;
 loading=(async()=>{{
  const status=document.getElementById('runtime');
  try{{
   status.textContent='Loading Python runtime for the first time…';
   if(!window.loadPyodide){{
    await new Promise((resolve,reject)=>{{
     const script=document.createElement('script');
     script.src='https://cdn.jsdelivr.net/pyodide/v0.27.7/full/pyodide.js';
     script.onload=resolve;script.onerror=()=>reject(Error('Could not download the Python runtime'));
     document.head.appendChild(script);
    }});
   }}
   pyodide=await loadPyodide();
   for(const [name,url] of Object.entries(deps)){{
    const response=await fetch(url);if(!response.ok)throw Error('Unable to load '+name);
    pyodide.FS.writeFile('/'+name,new Uint8Array(await response.arrayBuffer()));
   }}
   status.textContent='Python is ready. Edit a cell and press Run cell.';return pyodide;
  }}catch(e){{status.textContent='Runtime error: '+e.message;throw e;}}
 }})();return loading;
}}
async function runCell(button){{
 const cell=button.closest('.cell'), code=cell.querySelector('textarea').value, out=cell.querySelector('.output');
 button.disabled=true;out.textContent='Running…';
 try{{
  const p=await runtime();await p.loadPackagesFromImports(code);
  if(/matplotlib/.test(code))await p.runPythonAsync("import matplotlib; matplotlib.use('Agg')");
  p.globals.set('__lesson_code',code);
  const raw=await p.runPythonAsync(\`
import io, contextlib, json, base64
_stdout, _stderr, _figures = io.StringIO(), io.StringIO(), []
with contextlib.redirect_stdout(_stdout), contextlib.redirect_stderr(_stderr):
    exec(compile(__lesson_code, '<lesson-cell>', 'exec'), globals())
try:
    import matplotlib.pyplot as _plt
    for _n in _plt.get_fignums():
        _b=io.BytesIO(); _plt.figure(_n).savefig(_b,format='png',dpi=130,bbox_inches='tight')
        _figures.append(base64.b64encode(_b.getvalue()).decode('ascii'))
    _plt.close('all')
except ImportError: pass
json.dumps({{'stdout':_stdout.getvalue(),'stderr':_stderr.getvalue(),'figures':_figures}})
\`);
  const data=JSON.parse(raw);out.replaceChildren();
  const message=(data.stdout||'')+(data.stderr||'');
  if(message)out.append(document.createTextNode(message));
  for(const figure of data.figures||[]){{const img=document.createElement('img');img.alt='Python output figure';img.src='data:image/png;base64,'+figure;out.append(img);}}
  if(!message&&!(data.figures||[]).length)out.textContent='Cell completed without printed output.';
 }}catch(e){{out.textContent='Execution error:\\n'+(e.message||String(e));}}
 finally{{button.disabled=false;}}
}}
async function runAll(){{for(const b of document.querySelectorAll('.cell button'))await runCell(b);}}
// Python is deliberately initialized only after the reader runs a cell.
</script></body></html>"""
    target = SITE / "course" / course_slug / "lessons" / (notebook_path.stem + ".html")
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(page, encoding="utf-8")
    print(f"Published {target.relative_to(SITE)}: {index} runnable cells")

def main():
    for course in sorted(p for p in LECTURE.iterdir() if p.is_dir() and p.name != "references"):
        for notebook in sorted(course.rglob("*.ipynb")):
            if any(x.lower() in {"solutions","solution","answers","answer-keys"} for x in notebook.relative_to(course).parts):
                continue
            render(course, notebook)

if __name__ == "__main__":
    main()
