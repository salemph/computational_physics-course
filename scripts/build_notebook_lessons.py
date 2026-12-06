#!/usr/bin/env python3
"""Convert PDF chapters + Python code into interactive course pages."""
import json
import re
import subprocess
import fitz  # PyMuPDF
from pathlib import Path
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
LECTURE = ROOT / "lecture"
SITE = ROOT / "site"
COURSE_OUT = SITE / "course"
MANIFESTS = ROOT / "courses"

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
    
    /* PDF Text Styling */
    .pdf-text {{ font-size: 16px; line-height: 1.8; color: #25485a; margin-bottom: 48px; }}
    .pdf-text p {{ margin-bottom: 16px; }}
    
    /* Code Blocks */
    .code-header {{ background: #183c50; color: #fff; padding: 12px 16px; border-radius: 6px 6px 0 0; font-family: monospace; font-size: 14px; display: flex; justify-content: space-between; align-items: center; margin-top: 40px; }}
    
    .attachments {{ margin-top: 64px; padding-top: 32px; border-top: 2px dashed #e3e8e4; }}
    .attachments h3 {{ font-size: 20px; color: #183c50; margin-bottom: 16px; }}
    .file-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(200px, 1fr)); gap: 12px; }}
    .file-card {{ display: flex; align-items: center; gap: 12px; padding: 12px 16px; background: #f8faf7; border: 1px solid #e3e8e4; border-radius: 6px; text-decoration: none; color: #183c50; font-weight: 500; }}
    .file-card:hover {{ border-color: #b17d52; background: #fff; }}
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

def extract_pdf_chapter(pdf_path, start_marker, end_marker):
    """Extract text from PDF and format as paragraphs."""
    try:
        doc = fitz.open(pdf_path)
        full_text = "\n".join(page.get_text() for page in doc)
        
        start_idx = full_text.find(start_marker)
        if start_idx == -1:
            return "<p>Chapter text not found in PDF.</p>"
            
        end_idx = full_text.find(end_marker, start_idx + len(start_marker))
        if end_idx == -1:
            end_idx = len(full_text)
            
        chapter_text = full_text[start_idx:end_idx]
        
        # Split by double newlines to make paragraphs
        paragraphs = chapter_text.split('\n\n')
        html_text = "".join(f"<p>{p.strip().replace(chr(10), ' ')}</p>" for p in paragraphs if p.strip())
        
        return f'<div class="pdf-text">{html_text}</div>'
    except Exception as e:
        return f"<p>Error reading PDF: {e}</p>"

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

        out_dir = COURSE_OUT / slug 
        out_dir.mkdir(parents=True, exist_ok=True)

        sidebar_html = ""
        for item in data.get("lessons", []):
            sidebar_html += f'<li><a href="{item["file"]}"><span class="nav-number">{item["number"]:02d}</span> {item["title"]}</a></li>'

        # Attachments
        attachments_html = ""
        pdfs = list(source_folder.glob("*.pdf"))
        main_pdf = None
        for pdf in pdfs:
            if "Monte_carlo" in pdf.name or "Numerov_Schrodinger" in pdf.name:
                main_pdf = pdf
        
        if pdfs:
            attachments_html += '<div class="attachments"><h3>📄 Full PDF Lecture Notes</h3><div class="file-grid">'
            for pdf in pdfs:
                attachments_html += f'<a class="file-card" href="../../files/{slug}/{pdf.name}" target="_blank">📄 {pdf.name}</a>'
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
            body_html = str(soup.body) if soup.body else str(soup)
            content_soup = BeautifulSoup(body_html, "html.parser")
            
            for block in content_soup.select(".highlight-python pre, .highlight-pycon pre"):
                code_text = block.text
                new_code = content_soup.new_tag("code")
                new_code["class"] = "language-python"
                new_code.string = code_text
                new_pre = content_soup.new_tag("pre")
                new_pre.append(new_code)
                block.parent.replace_with(new_pre)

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
            print(f"  -> Saved Notebook: {lesson_file}")
            html_file.unlink()

        # 2. Process Missing Lessons (Extract from PDF + Add Python Code)
        for i, item in enumerate(data.get("lessons", [])):
            if item["file"] not in generated_files:
                print(f"  -> Building from PDF & Code: {item['title']}")
                
                content = ""
                
                # Part A: Extract PDF Text
                if main_pdf:
                    start_marker = item["title"].split("—")[-1].strip() if "—" in item["title"] else item["title"]
                    next_title = data["lessons"][i+1]["title"] if i+1 < len(data["lessons"]) else "Appendix A"
                    end_marker = next_title.split("—")[-1].strip() if "—" in next_title else next_title
                    content += extract_pdf_chapter(main_pdf, start_marker, end_marker)
                
                # Part B: Append Python Code
                code_dirs = sorted([d for d in source_folder.iterdir() if d.is_dir() and (d.name.endswith("_codes") or d.name == "lecture_codes")])
                if code_dirs:
                    content += '<h3 style="margin-top:60px; color:#183c50; border-bottom:2px solid #e3e8e4; padding-bottom:10px;">💻 Interactive Python Scripts</h3>'
                    for cdir in code_dirs:
                        for py in cdir.rglob("*.py"):
                            try:
                                code_text = py.read_text(encoding="utf-8")
                                code_text = code_text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                                content += f'<div class="code-header"><strong>{py.name}</strong><span>▶ Run Python</span></div>'
                                content += f'<pre><code class="language-python">{code_text}</code></pre>'
                            except Exception:
                                pass

                page_html = HTML_TEMPLATE.format(
                    title=item["title"],
                    slug=slug,
                    sidebar_links=sidebar_html,
                    content=content,
                    attachments=attachments_html
                )
                (out_dir / item["file"]).write_text(page_html, encoding="utf-8")

def slugify(name: str) -> str:
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", name)
    return re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()

if __name__ == "__main__":
    build_notebook_pages()
