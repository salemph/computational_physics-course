#!/usr/bin/env python3
"""Convert Jupyter Notebooks into interactive pages, with fallbacks for missing ones."""
import json
import re
import subprocess
from pathlib import Path
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
LECTURE = ROOT / "lecture"
SITE = ROOT / "site"
COURSE_OUT = SITE / "course"
MANIFESTS = ROOT / "courses"

# Note the relative paths are now ../../ instead of ../../../
HTML_TEMPLATE = """
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width,initial-scale=1">
  <title>{title} | Computational Physics</title>
  <link rel="stylesheet" href="../../assets/css/site.css">
  <link rel="stylesheet" href="../../assets/css/course-editorial.css">
  <link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/codemirror.min.css">
  <script defer src="../../assets/js/site.js"></script>
  
  <script>window.MathJax = {{ tex: {{ inlineMath: [['\\\\(', '\\\\)']], displayMath: [['\\\\[', '\\\\]']] }}, svg: {{ fontCache: 'global' }} }};</script>
  <script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>
  
  <script src="https://cdn.jsdelivr.net/pyodide/v0.25.0/full/pyodide.js"></script>
  <script src="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/codemirror.min.js"></script>
  <script src="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/mode/python/python.min.js"></script>

  <style>
    .lesson-layout {{ max-width: 1200px; margin: 0 auto; padding: 40px 24px; display: grid; grid-template-columns: 240px 1fr; gap: 48px; }}
    .lesson-sidebar {{ position: sticky; top: 100px; align-self: start; }}
    .lesson-content {{ min-width: 0; }}
    .lesson-content img {{ max-width: 100%; height: auto; border-radius: 6px; }}
    .jupyter-wrapper {{ overflow-x: auto; }}
    .jp-InputPrompt, .jp-OutputPrompt {{ display: none !important; }}
    
    .attachments {{ margin-top: 64px; padding-top: 32px; border-top: 2px dashed #e3e8e4; }}
    .attachments h3 {{ font-size: 20px; color: #183c50; margin-bottom: 16px; }}
    .attachments p {{ font-size: 14px; color: #5b7078; margin-bottom: 24px; }}
    .file-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(200px, 1fr)); gap: 12px; }}
    .file-card {{ display: flex; align-items: center; gap: 12px; padding: 12px 16px; background: #f8faf7; border: 1px solid #e3e8e4; border-radius: 6px; text-decoration: none; color: #183c50; font-weight: 500; }}
    .file-card:hover {{ border-color: #b17d52; background: #fff; }}
    .coming-soon {{ background: #f4ede6; padding: 32px; border-radius: 6px; color: #183c50; border: 1px solid #e3e8e4; }}
    .coming-soon h2 {{ margin-top: 0; font-size: 24px; }}
  </style>
</head>
<body>
  <header class="header">
    <div class="nav">
      <a class="brand" href="../../index.html"><span class="brand-mark">∇</span> COMPUTATIONAL PHYSICS</a>
      <nav class="links">
        <a href="../{slug}.html">← Back to Course</a>
        <a href="../../index.html">Home</a>
      </nav>
    </div>
  </header>

  <div class="lesson-layout">
    <aside class="lesson-sidebar course-sidebar">
      <a class="sidebar-home" href="../{slug}.html">Course Overview</a>
      <div class="sidebar-label">LESSONS</div>
      <ol>{sidebar_links}</ol>
    </aside>
    <main class="lesson-content">
      {content}
      {attachments}
    </main>
  </div>
</body>
</html>
"""

def build_notebook_pages():
    if not MANIFESTS.is_dir(): return

    for manifest_path in sorted(MANIFESTS.glob("*/course.json")):
        data = json.loads(manifest_path.read_text())
        slug = data["slug"]
        
        source_folder = None
        for folder in LECTURE.iterdir():
            if folder.is_dir() and slugify(folder.name) == slug:
                source_folder = folder
                break
        if not source_folder: continue

        lessons_dir = source_folder / "lessons"
        notebooks = sorted(lessons_dir.glob("*.ipynb")) if lessons_dir.is_dir() else []

        # FLATTENED PATH: no /lessons/ folder anymore
        out_dir = COURSE_OUT / slug 
        out_dir.mkdir(parents=True, exist_ok=True)

        # Build Sidebar
        sidebar_html = ""
        for item in data.get("lessons", []):
            sidebar_html += f'<li><a href="{item["file"]}"><span class="nav-number">{item["number"]:02d}</span> {item["title"]}</a></li>'

        # Build Attachments (PDFs and Codes)
        attachments_html = ""
        pdfs = list(source_folder.glob("*.pdf"))
        code_dirs = sorted([d for d in source_folder.iterdir() if d.is_dir() and (d.name.endswith("_codes") or d.name == "lecture_codes")])
        if pdfs or code_dirs:
            attachments_html += '<div class="attachments"><h3>📦 Attached Course Materials</h3><p>Download the full PDFs and raw code files for this course.</p><div class="file-grid">'
            for pdf in pdfs:
                attachments_html += f'<a class="file-card" href="../../files/{slug}/{pdf.name}" target="_blank">📄 {pdf.name}</a>'
            for cdir in code_dirs:
                attachments_html += f'<a class="file-card" href="../../files/{slug}/{cdir.name}/" target="_blank">📁 {cdir.name.replace("_", " ").title()}</a>'
            attachments_html += '</div></div>'

        # 1. Process Actual Notebooks
        generated_files = set()
        for nb in notebooks:
            print(f"Converting {nb.name}...")
            try:
                subprocess.run(["jupyter", "nbconvert", "--to", "html", "--template", "basic", str(nb)], check=True, capture_output=True)
            except subprocess.CalledProcessError:
                continue

            html_file = nb.with_suffix(".html")
            soup = BeautifulSoup(html_file.read_text(encoding="utf-8"), "html.parser")
            content_soup = BeautifulSoup(str(soup.body), "html.parser")
            
            for block in content_soup.select(".highlight-python pre, .highlight-pycon pre"):
                code_text = block.text
                new_code = content_soup.new_tag("code")
                new_code["class"] = "language-python"
                new_code.string = code_text
                new_pre = content_soup.new_tag("pre")
                new_pre.append(new_code)
                block.parent.replace_with(new_pre)

            # Match with JSON
            lesson_file = f"{nb.stem}.html"
            for item in data.get("lessons", []):
                if item["title"].lower() in nb.stem.lower() or nb.stem.lower() in item["file"]:
                    lesson_file = item["file"]
                    break
            generated_files.add(lesson_file)

            page_html = HTML_TEMPLATE.format(
                title=nb.stem.replace("_", " ").title(),
                slug=slug,
                sidebar_links=sidebar_html,
                content=str(content_soup),
                attachments=attachments_html
            )
            (out_dir / lesson_file).write_text(page_html, encoding="utf-8")
            print(f"  -> Saved: {lesson_file}")
            html_file.unlink()

        # 2. Process Missing Lessons (Create Fallback Pages)
        for item in data.get("lessons", []):
            if item["file"] not in generated_files:
                print(f"  -> Creating fallback page: {item['file']}")
                fallback_content = f"""
                <div class="coming-soon">
                    <h2>{item['title']} — Interactive Notebook Pending</h2>
                    <p>This chapter is part of the lecture notes, but the interactive Jupyter Notebook (.ipynb) has not been created for it yet.</p>
                    <p>You can still read the full theory and download the Python/Fortran code using the links below.</p>
                </div>
                """
                page_html = HTML_TEMPLATE.format(
                    title=item["title"],
                    slug=slug,
                    sidebar_links=sidebar_html,
                    content=fallback_content,
                    attachments=attachments_html
                )
                (out_dir / item["file"]).write_text(page_html, encoding="utf-8")

def slugify(name: str) -> str:
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", name)
    return re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()

if __name__ == "__main__":
    build_notebook_pages()
