#!/usr/bin/env python3
"""Convert Jupyter Notebooks into interactive course lesson pages."""
import json
import re
import shutil
import subprocess
from pathlib import Path
from bs4 import BeautifulSoup

ROOT = Path(__file__).resolve().parents[1]
LECTURE = ROOT / "lecture"
SITE = ROOT / "site"
COURSE_OUT = SITE / "course"
MANIFESTS = ROOT / "courses"
BASE = "/computational_physics-course"

# We use a standard template for every lesson
HTML_TEMPLATE = """
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width,initial-scale=1">
  <title>{title} | Computational Physics</title>
  <link rel="stylesheet" href="/computational_physics-course/assets/css/site.css">
  <link rel="stylesheet" href="/computational_physics-course/assets/css/course-editorial.css">
  <link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/codemirror.min.css">
  <script defer src="/computational_physics-course/assets/js/site.js"></script>
  
  <!-- MathJax for equations -->
  <script>window.MathJax = {{ tex: {{ inlineMath: [['\\\\(', '\\\\)']], displayMath: [['\\\\[', '\\\\]']] }}, svg: {{ fontCache: 'global' }} }};</script>
  <script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-svg.js"></script>
  
  <!-- Pyodide for interactive Python -->
  <script src="https://cdn.jsdelivr.net/pyodide/v0.25.0/full/pyodide.js"></script>
  <script src="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/codemirror.min.js"></script>
  <script src="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/mode/python/python.min.js"></script>

  <style>
    .lesson-layout {{ max-width: 1200px; margin: 0 auto; padding: 40px 24px; display: grid; grid-template-columns: 240px 1fr; gap: 48px; }}
    .lesson-sidebar {{ position: sticky; top: 100px; align-self: start; }}
    .lesson-content {{ min-width: 0; }}
    .lesson-content img {{ max-width: 100%; height: auto; border-radius: 6px; }}
    .jupyter-wrapper {{ overflow-x: auto; }}
    /* Hide the default Jupyter input prompts to clean up the look */
    .jp-InputPrompt, .jp-OutputPrompt {{ display: none !important; }}
  </style>
</head>
<body>
  <header class="header">
    <div class="nav">
      <a class="brand" href="/computational_physics-course/"><span class="brand-mark">∇</span> COMPUTATIONAL PHYSICS</a>
      <nav class="links">
        <a href="/computational_physics-course/course/{slug}.html">← Back to Course</a>
        <a href="/computational_physics-course/">Home</a>
      </nav>
    </div>
  </header>

  <div class="lesson-layout">
    <aside class="lesson-sidebar course-sidebar">
      <a class="sidebar-home" href="/computational_physics-course/course/{slug}.html">Course Overview</a>
      <div class="sidebar-label">LESSONS</div>
      <ol>
        {sidebar_links}
      </ol>
    </aside>

    <main class="lesson-content">
      {content}
    </main>
  </div>
</body>
</html>
"""

def build_notebook_pages():
    if not MANIFESTS.is_dir():
        return

    for manifest_path in sorted(MANIFESTS.glob("*/course.json")):
        data = json.loads(manifest_path.read_text())
        slug = data["slug"]
        
        # Find the corresponding source folder in lecture/
        # Note: we handle the typo in the folder name gracefully
        source_folder = None
        for folder in LECTURE.iterdir():
            if folder.is_dir() and slugify(folder.name) == slug:
                source_folder = folder
                break
        if not source_folder:
            continue

        lessons_dir = source_folder / "lessons"
        if not lessons_dir.is_dir():
            continue

        notebooks = sorted(lessons_dir.glob("*.ipynb"))
        if not notebooks:
            continue

        # Build sidebar HTML
        sidebar_html = ""
        for item in data.get("lessons", []):
            sidebar_html += f'<li><a href="/computational_physics-course/course/{slug}/{item["file"]}"><span class="nav-number">{item["number"]:02d}</span> {item["title"]}</a></li>'

        out_dir = COURSE_OUT / slug
        out_dir.mkdir(parents=True, exist_ok=True)

        for nb in notebooks:
            # Convert Notebook to HTML
            print(f"Converting {nb.name}...")
            try:
                subprocess.run(
                    ["jupyter", "nbconvert", "--to", "html", "--template", "basic", str(nb)],
                    check=True, capture_output=True
                )
            except subprocess.CalledProcessError:
                print(f"Failed to convert {nb.name}")
                continue

            html_file = nb.with_suffix(".html")
            soup = BeautifulSoup(html_file.read_text(encoding="utf-8"), "html.parser")
            
            # Extract body content
            body = soup.body
            content = str(body) if body else ""
            
            # Clean up Jupyter styles that conflict with our site
            for style in soup.find_all("style"):
                style.decompose()

            # The Pyodide script looks for <pre><code class="language-python">.
            # Jupyter outputs <div class="highlight-python"><pre>...</pre></div>
            # We rewrite the code blocks to standard format so site.js picks them up.
            content_soup = BeautifulSoup(content, "html.parser")
            for block in content_soup.select(".highlight-python pre, .highlight-pycon pre"):
                code_text = block.text
                new_code = content_soup.new_tag("code")
                new_code["class"] = "language-python"
                new_code.string = code_text
                new_pre = content_soup.new_tag("pre")
                new_pre.append(new_code)
                block.parent.replace_with(new_pre)

            # Find matching file name from manifest (to link correctly)
            lesson_file = None
            for item in data.get("lessons", []):
                if item["title"].lower() in nb.stem.lower() or nb.stem.lower() in item["file"]:
                    lesson_file = item["file"]
                    break
            if not lesson_file:
                lesson_file = f"{nb.stem}.html"

            # Generate Final Page
            page_html = HTML_TEMPLATE.format(
                title=nb.stem.replace("_", " ").title(),
                slug=slug,
                sidebar_links=sidebar_html,
                content=str(content_soup)
            )

            target = out_dir / lesson_file
            target.write_text(page_html, encoding="utf-8")
            print(f"  -> Saved interactive page: {target.name}")

            # Clean up the intermediate HTML generated by nbconvert
            html_file.unlink()

def slugify(name: str) -> str:
    name = re.sub(r"([a-z0-9])([A-Z])", r"\1-\2", name)
    return re.sub(r"[^A-Za-z0-9]+", "-", name).strip("-").lower()

if __name__ == "__main__":
    build_notebook_pages()
