#!/usr/bin/env python3
"""Convert published course PDFs into navigable HTML reading pages.

Uses PyMuPDF4LLM for layout-aware text, table and image extraction. Original
PDFs remain available. Extracted Markdown is converted to HTML and MathJax
renders any LaTeX math delimiters retained by the extractor.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

import markdown
import pymupdf4llm

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "site"
COURSE_ROOT = SITE / "course"
BASE = "/computational_physics-course"


def safe_stem(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "-", Path(name).stem).strip("-")


def page_template(title: str, course_title: str, body: str, pdf_url: str, course_url: str) -> str:
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(title)} | {html.escape(course_title)}</title>
<link rel="stylesheet" href="../../assets/css/site.css">
<link rel="stylesheet" href="{BASE}/assets/css/lecture-reading.css">
<script>
window.MathJax = {{
  tex: {{ inlineMath: [['$', '$'], ['\\\\(', '\\\\)']], displayMath: [['$$', '$$'], ['\\\\[', '\\\\]']] }},
  options: {{ skipHtmlTags: ['script', 'noscript', 'style', 'textarea', 'pre', 'code'] }}
}};
</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"></script>
</head>
<body class="lecture-reading">
<header class="reading-header">
  <a href="{course_url}">← Back to {html.escape(course_title)}</a>
  <a href="{pdf_url}" target="_blank" rel="noopener">Original PDF ↗</a>
</header>
<main class="reading-main">
  <div class="reading-kicker">COMPUTATIONAL PHYSICS · HTML LECTURE</div>
  <h1>{html.escape(title)}</h1>
  <p class="reading-note">Converted from the original course PDF. Mathematical expressions and complex page layouts may require editorial review.</p>
  <article class="lecture-content">{body}</article>
  <nav class="reading-footer"><a href="{pdf_url}">Open or download original PDF</a> · <a href="{course_url}">Course overview</a></nav>
</main>
</body>
</html>
"""


def main() -> None:
    catalog_path = COURSE_ROOT / "catalog.json"
    catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
    for course in catalog.get("courses", []):
        slug = course["slug"]
        course_title = course["title"]
        course_page = COURSE_ROOT / f"{slug}.html"
        course_url = f"{BASE}/course/{slug}.html"
        page_html = course_page.read_text(encoding="utf-8") if course_page.exists() else ""

        for item in course.get("pdfs", []):
            rel = Path(item["path"])
            pdf_path = COURSE_ROOT / slug / rel
            if not pdf_path.is_file():
                print(f"WARNING: missing PDF: {pdf_path}")
                continue

            output_dir = pdf_path.parent
            image_dir = output_dir / "media" / safe_stem(pdf_path.name)
            image_dir.mkdir(parents=True, exist_ok=True)
            markdown_text = pymupdf4llm.to_markdown(
                str(pdf_path),
                write_images=True,
                image_path=str(image_dir),
                image_format="png",
                dpi=150,
            )
            # Keep extracted images local and use paths relative to this HTML page.
            image_prefix = image_dir.relative_to(ROOT).as_posix() + "/"
            markdown_text = markdown_text.replace(
                image_prefix, "media/" + safe_stem(pdf_path.name) + "/"
            )
            markdown_text = markdown_text.replace(
                str(image_dir).replace("\\\\", "/") + "/",
                "media/" + safe_stem(pdf_path.name) + "/",
            )
            body = markdown.markdown(
                markdown_text,
                extensions=["tables", "fenced_code", "sane_lists", "toc"],
                output_format="html5",
            )
            pdf_url = item["url"]
            title = pdf_path.stem.replace("_", " ").replace("-", " ")
            html_name = safe_stem(pdf_path.name) + ".html"
            html_path = output_dir / html_name
            html_path.write_text(
                page_template(title, course_title, body, pdf_url, course_url),
                encoding="utf-8",
            )

            html_url = f"{BASE}/course/{slug}/{(rel.parent / html_name).as_posix()}"
            item["html_url"] = html_url
            link = (
                f'<a href="{html.escape(pdf_url, quote=True)}" target="_blank" rel="noopener">'
                f'{html.escape(item["name"])}</a>'
            )
            replacement = link + (
                f' <a class="html-reading-link" href="{html.escape(html_url, quote=True)}">'
                f'Read as HTML ↗</a>'
            )
            if link in page_html:
                page_html = page_html.replace(link, replacement, 1)
            print(f"Converted {pdf_path.name} -> {html_path}")

        if course_page.exists():
            course_page.write_text(page_html, encoding="utf-8")

    catalog_path.write_text(
        json.dumps(catalog, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
