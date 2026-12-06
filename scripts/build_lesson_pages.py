#!/usr/bin/env python3
"""Turn generated course books into OpenMC-style, per-lesson documentation sites."""

from __future__ import annotations
import json
import re
from pathlib import Path
from bs4 import BeautifulSoup, NavigableString, Tag

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "site"
COURSE = SITE / "course"
MANIFESTS = ROOT / "courses" 
BASE = "/computational_physics-course"

def slugify(value):
    value = re.sub(r"<[^>]+>", "", str(value))
    value = re.sub(r"[^a-zA-Z0-9]+", "-", value).strip("-").lower()
    return value or "lesson"

def lesson_sections(main):
    sections = []
    theory = main.select_one("#lecture-theory")
    if theory:
        headings = theory.find_all(["h2", "h3"])
        # Authored manuscripts usually use h2 for chapters. PDF-derived books
        # use h3 for the PDF's outline entries, with one wrapper h2 for the file.
        h2s = [h for h in headings if h.name == "h2" and h.get_text(" ", strip=True).lower() != "lecture theory"]
        h3s = [h for h in headings if h.name == "h3"]
        # Authored Markdown courses have a real hierarchy: each source part starts
        # with an h2 (the source h1 shifted by one level). Use those chapter
        # boundaries. PDF extraction, however, may have no outline at all; its
        # fallback h3 headings are merely the first line of each PDF page and
        # must NEVER become lesson titles.
        # FIX #8: Changed >= 2 to >= 1 so single-chapter documents are still sectioned
        if len(h2s) >= 1:
            chosen = h2s
        else:
            chapter_pattern = re.compile(
                r"^(?:part\s+\d+|chapter\s+\d+|appendix\s+[a-z0-9]+)\b",
                re.I,
            )
            chosen = [
                h for h in h3s
                if chapter_pattern.match(h.get_text(" ", strip=True))
            ]
            # If the PDF has no reliable chapter markers, keep it as one
            # coherent reading lesson rather than manufacturing page-sized
            # pseudo-lessons from arbitrary text/code lines.
            if not chosen:
                chosen = []
        if chosen:
            for heading in chosen:
                nodes = [heading]
                current = heading
                while True:
                    current = current.find_next_sibling()
                    if current is None:
                        break
                    if current.name in ("h2", "h3") and current in chosen:
                        break
                    nodes.append(current)
                sections.append({"title": heading.get_text(" ", strip=True), "nodes": nodes})
        elif theory.find(["p", "figure", "table", "pre", "img"]):
            sections.append({
                "title": "Lecture theory",
                "nodes": list(theory.contents),
            })
    # Notebook-based lessons are separate lessons after the theory chapters.
    notebooks = main.select_one("#interactive-lessons")
    if notebooks:
        for heading in notebooks.find_all("h3"):
            nodes = [heading]
            current = heading
            while True:
                current = current.find_next_sibling()
                # FIX #6: Removed dead `current is not heading` condition.
                # `current` is always a sibling of heading, never heading itself.
                if current is None or current.name in ("h2", "h3"):
                    break
                nodes.append(current)
            sections.append({"title": heading.get_text(" ", strip=True), "nodes": nodes})
    # Keep the source-code collection accessible as a final dedicated lesson.
    library = main.select_one("#python-library")
    if library:
        nodes = list(library.contents)
        sections.append({"title": "Interactive Python code library", "nodes": nodes})
    return sections

def nav_html(sections, active, course_slug):
    groups = []
    for i, section in enumerate(sections, 1):
        href = f"{BASE}/course/{course_slug}/{i:02d}-{slugify(section['title'])}.html"
        cls = ' class="active"' if i == active else ""
        groups.append(f'<li{cls}><a href="{href}"><span class="nav-number">{i:02d}</span>{section["title"]}</a></li>')
    return '<aside class="course-sidebar"><a class="sidebar-home" href="' + BASE + '/course/' + course_slug + '.html">Course overview</a><div class="sidebar-label">COURSE CONTENTS</div><ol>' + "".join(groups) + '</ol></aside>'

def add_shell_styles(soup):
    style = soup.new_tag("style")
    style.string = """
    .book-layout{max-width:1680px;grid-template-columns:250px minmax(0,1fr) 235px;gap:34px;padding:28px 24px 90px}
    .course-sidebar{position:sticky;top:18px;max-height:calc(100vh - 36px);overflow:auto;border-right:1px solid var(--line);padding:8px 18px 20px 0}
    .sidebar-home{display:block;color:#294b5c;text-decoration:none;font:700 13px Manrope,Arial,sans-serif;padding:8px 10px;margin-bottom:22px;border-radius:4px;background:#edf2ef}
    .sidebar-label{font:700 10px ui-monospace,monospace;letter-spacing:.12em;color:#967354;margin:0 0 12px 10px}
    .course-sidebar ol{list-style:none;margin:0;padding:0}
    .course-sidebar li{margin:2px 0}
    .course-sidebar li a{display:flex;gap:9px;align-items:flex-start;padding:8px 10px;border-radius:4px;text-decoration:none;color:#5b7078;font:12px/1.5 Manrope,Arial,sans-serif}
    .course-sidebar li a:hover{background:#f0f3ef;color:#24485a}
    .course-sidebar li.active a{background:#e9efeb;color:#183c50;font-weight:700;border-left:3px solid #b17d52;padding-left:7px}
    .nav-number{font:10px ui-monospace,monospace;color:#a17b59;padding-top:2px}
    .lesson-pager{display:flex;justify-content:space-between;gap:20px;margin:58px 0 0;padding-top:22px;border-top:1px solid var(--line)}
    .lesson-pager a{max-width:48%;text-decoration:none;color:#31556a;font:13px/1.5 Manrope,Arial,sans-serif;padding:12px 15px;border:1px solid var(--line);border-radius:5px}
    .lesson-pager a:hover{background:#f0f3ef}
    .lesson-kicker{font:11px ui-monospace,monospace;letter-spacing:.12em;color:#9a7655;text-transform:uppercase;margin:0 0 12px}
    .course-overview{display:grid;gap:12px;margin-top:32px}
    .course-overview a{display:block;text-decoration:none;padding:18px 20px;border:1px solid var(--line);background:#fff;border-radius:5px;color:#25485a}
    .course-overview a:hover{border-color:#b17d52;background:#f8faf7}
    .course-overview strong{display:block;font:700 16px Manrope,Arial,sans-serif;margin-bottom:5px}
    .course-overview span{font:12px/1.5 Manrope,Arial,sans-serif;color:#718087}
    @media(max-width:1100px){.book-layout{grid-template-columns:210px minmax(0,1fr);gap:24px}.book-toc{display:none}}
    @media(max-width:760px){.book-layout{display:block;padding:18px 15px 60px}.course-sidebar{position:relative;top:auto;max-height:260px;border:1px solid var(--line);padding:12px;margin-bottom:25px}.book-main{max-width:none}}
    """
    # FIX #3: Guard against missing <head>
    if soup.head:
        soup.head.append(style)

def write_page(source_soup, outpath, title, subtitle, body_nodes, sidebar, toc_nodes, pager=None, overview=False):
    soup = BeautifulSoup(str(source_soup), "html.parser")
    main = soup.select_one(".book-main")
    if not main:
        return
    main.clear()
    kicker = soup.new_tag("p", attrs={"class":"lesson-kicker"})
    kicker.string = "COURSE OVERVIEW" if overview else "LESSON"
    main.append(kicker)
    h1 = soup.new_tag("h1", attrs={"class":"book-title"})
    h1.string = title
    main.append(h1)
    p = soup.new_tag("p", attrs={"class":"book-subtitle"})
    p.string = subtitle
    main.append(p)
    if overview:
        cards = soup.new_tag("div", attrs={"class":"course-overview"})
        for idx, item in enumerate(body_nodes, 1):
            a = soup.new_tag("a", href=item["href"])
            strong = soup.new_tag("strong"); strong.string = f"{idx:02d} · {item['title']}"
            span = soup.new_tag("span"); span.string = "Open lesson"
            a.append(strong); a.append(span); cards.append(a)
        main.append(cards)
    else:
        for node in body_nodes:
            fragment = BeautifulSoup(str(node), "html.parser")
            for element in list(fragment.contents):
                main.append(element)
        if pager:
            nav = soup.new_tag("nav", attrs={"class":"lesson-pager"})
            # FIX #11: Removed unused `side` variable from tuple unpacking
            for label, href in pager:
                if href:
                    a = soup.new_tag("a", href=href)
                    a.string = label
                    nav.append(a)
                else:
                    span = soup.new_tag("span"); span.string = ""
                    nav.append(span)
            main.append(nav)

    layout = soup.select_one(".book-layout")
    # FIX #5: Guard against missing .book-layout
    if not layout:
        return

    old_sidebar = soup.select_one(".course-sidebar")
    if old_sidebar: old_sidebar.decompose()

    # FIX #2: Insert children of the parsed fragment, not the Document object
    side_soup = BeautifulSoup(sidebar, "html.parser")
    for child in list(side_soup.children):
        layout.insert(0, child)

    toc = soup.select_one(".book-toc")
    if toc:
        toc.clear()
        h = soup.new_tag("h2"); h.string = "On this page"; toc.append(h)
        if toc_nodes:
            ol = soup.new_tag("ol")
            for heading in toc_nodes:
                li = soup.new_tag("li")
                a = soup.new_tag("a", href="#" + heading["id"]); a.string = heading["label"]
                li.append(a); ol.append(li)
            toc.append(ol)
        else:
            small = soup.new_tag("p"); small.string = "No section headings"; toc.append(small)
    add_shell_styles(soup)
    # FIX #4: Guard against missing <title>
    if soup.title:
        soup.title.string = title + " | Computational Physics"
    outpath.parent.mkdir(parents=True, exist_ok=True)
    outpath.write_text(str(soup), encoding="utf-8")

def build(path):
    soup = BeautifulSoup(path.read_text(encoding="utf-8"), "html.parser")
    main = soup.select_one(".book-main")
    if not main:
        return
    title_tag = main.select_one("h1.book-title")
    subtitle_tag = main.select_one("p.book-subtitle")
    course_title = title_tag.get_text(" ", strip=True) if title_tag else path.stem
    subtitle = subtitle_tag.get_text(" ", strip=True) if subtitle_tag else ""
    sections = lesson_sections(main)
    if not sections:
        return
    slug = path.stem
    folder = COURSE / slug
    items = []
    for i, section in enumerate(sections, 1):
        filename = f"{i:02d}-{slugify(section['title'])}.html"
        href = f"{BASE}/course/{slug}/{filename}"
        items.append({"title": section["title"], "href": href, "filename": filename})
    for i, section in enumerate(sections, 1):
        toc = []
        for node in section["nodes"]:
            if isinstance(node, Tag) and re.fullmatch(r"h[2-6]", node.name or ""):
                label = node.get_text(" ", strip=True)
                ident = node.get("id") or slugify(label)
                node["id"] = ident
                toc.append({"id": ident, "label": label})
        # FIX: Use 2-tuples instead of 3-tuples (removed unused `side`)
        prev_href = items[i-2]["href"] if i > 1 else None
        next_href = items[i]["href"] if i < len(items) else None
        pager = []
        if prev_href: pager.append((f"← Previous: {items[i-2]['title']}", prev_href))
        if next_href: pager.append((f"Next: {items[i]['title']} →", next_href))
        sidebar = nav_html(items, i, slug)
        write_page(soup, folder / items[i-1]["filename"], section["title"], subtitle, section["nodes"], sidebar, toc, pager)
    overview_nodes = [{"title": x["title"], "href": x["href"]} for x in items]
    sidebar = nav_html(items, 0, slug)
    # FIX #1: Write overview to folder/index.html instead of overwriting source file
    write_page(soup, folder / "index.html", course_title, subtitle, overview_nodes, sidebar, [], overview=True)
    print(f"Built {len(items)} lesson pages for {slug}")

def main():
    for path in sorted(COURSE.glob("*.html")):
        build(path)
def inject_sidebar_into_course_pages() -> None:
    """Append a lesson-list to the aside.course-rail of each course landing page."""
    if not MANIFESTS.is_dir():
        print(f"No {MANIFESTS} directory — skipping sidebar injection")
        return
    for page_path in sorted(COURSE.glob("*.html")):
        slug = page_path.stem
        manifest_path = MANIFESTS / slug / "course.json"
        if not manifest_path.is_file():
            continue
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (ValueError, OSError) as exc:
            print(f"Skipping {page_path}: {exc}")
            continue
        if not manifest.get("lessons"):
            continue

        soup = BeautifulSoup(page_path.read_text(encoding="utf-8"), "html.parser")
        rail = soup.select_one("aside.course-rail")
        if not rail:
            continue
        sticky = rail.select_one(".rail-sticky") or rail
        old = sticky.select_one(".rail-lessons")
        if old:
            old.decompose()
        nav = soup.new_tag("div", attrs={"class": "rail-lessons"})
        label = soup.new_tag("span", attrs={"class": "rail-label"})
        label.string = "COURSE CONTENTS"
        nav.append(label)
        ol = soup.new_tag("ol")
        for lesson in manifest["lessons"]:
            li = soup.new_tag("li")
            a = soup.new_tag("a", href=f"{slug}/{lesson['file']}")
            a.string = f"{lesson['number']:02d} · {lesson['title']}"
            li.append(a)
            ol.append(li)
        nav.append(ol)
        sticky.append(nav)
        page_path.write_text(str(soup), encoding="utf-8")
        print(f"Injected lesson sidebar into {page_path}")


def generate_search_index() -> None:
    """Write site/search-index.json — a fallback index for local search."""
    docs = []
    for page in sorted(COURSE.rglob("*.html")):
        soup = BeautifulSoup(page.read_text(encoding="utf-8"), "html.parser")
        title_el = soup.find("h1")
        title = title_el.get_text(" ", strip=True) if title_el else page.stem
        headings = [h.get_text(" ", strip=True) for h in soup.find_all(["h2", "h3"])]
        text = soup.get_text(" ", strip=True)[:2000]
        docs.append({
            "url": "/" + page.relative_to(SITE).as_posix(),
            "title": title,
            "headings": headings,
            "excerpt": text,
        })
    out = SITE / "search-index.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(docs, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Wrote {len(docs)} entries to {out}")
def add_interactive_scripts(soup):
    """Inject Pyodide and CodeMirror to make Python blocks runnable."""
    # 1. Pyodide for running Python
    pyodide_script = soup.new_tag("script", src="https://cdn.jsdelivr.net/pyodide/v0.25.0/full/pyodide.js")
    soup.head.append(pyodide_script)

    # 2. CodeMirror for a nice code editor UI
    cm_css = soup.new_tag("link", rel="stylesheet", href="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/codemirror.min.css")
    soup.head.append(cm_css)
    cm_js = soup.new_tag("script", src="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/codemirror.min.js")
    soup.head.append(cm_js)
    cm_py = soup.new_tag("script", src="https://cdnjs.cloudflare.com/ajax/libs/codemirror/5.65.16/mode/python/python.min.js")
    soup.head.append(cm_py)

    # 3. The logic to find Python blocks, make them editable, and run them
    logic = soup.new_tag("script")
    logic.string = """
    document.addEventListener("DOMContentLoaded", async () => {
      let pyodide = await loadPyodide();
      const pyBlocks = document.querySelectorAll("pre code.language-python");
      
      pyBlocks.forEach((block, index) => {
        const pre = block.parentElement;
        const container = document.createElement("div");
        container.className = "interactive-code-container";
        
        // Create Editor
        const textarea = document.createElement("textarea");
        textarea.value = block.innerText;
        container.appendChild(textarea);
        
        // Create Run Button
        const btn = document.createElement("button");
        btn.innerText = "▶ Run Python";
        btn.className = "run-btn";
        container.appendChild(btn);
        
        // Output area
        const output = document.createElement("div");
        output.className = "code-output";
        container.appendChild(output);
        
        // Replace static pre with interactive container
        pre.replaceWith(container);
        
        // Initialize CodeMirror
        const editor = CodeMirror.fromTextArea(textarea, {
          mode: "python",
          lineNumbers: true,
          theme: "default"
        });
        
        // Run logic
        btn.addEventListener("click", async () => {
          btn.innerText = "Running...";
          btn.disabled = true;
          output.innerHTML = "";
          try {
            // Setup matplotlib
            await pyodide.loadPackage("matplotlib");
            await pyodide.runPythonAsync(`
              import matplotlib
              matplotlib.use("module://matplotlib_pyodide.wasm_backend")
              import matplotlib.pyplot as plt
              from io import StringIO
              import sys
            `);
            
            // Capture stdout and figures
            const result = await pyodide.runPythonAsync(`
import io, base64
_buf = io.StringIO()
sys.stdout = _buf
try:
${editor.getValue().split('\\n').map(line => "    " + line).join('\\n')}
finally:
    sys.stdout = sys.__stdout__
_buf.getvalue()
            `);
            
            output.innerHTML = `<pre>${result}</pre>`;
            
            // Render any active matplotlib figures
            const fig_b64 = await pyodide.runPythonAsync(`
import matplotlib.pyplot as plt
from io import BytesIO
import base64
if plt.get_fignums():
    _fig = plt.gcf()
    _buf = BytesIO()
    _fig.savefig(_buf, format='png', bbox_inches='tight')
    _buf.seek(0)
    _img = base64.b64encode(_buf.read()).decode('utf-8')
    plt.close('all')
    _img
else:
    ""
            `);
            
            if (fig_b64) {
                const img = document.createElement("img");
                img.src = "data:image/png;base64," + fig_b64;
                img.style.maxWidth = "100%";
                output.appendChild(img);
            }
            
          } catch (err) {
            output.innerHTML = `<div class="error">${err.message}</div>`;
          }
          btn.innerText = "▶ Run Python";
          btn.disabled = false;
        });
      });
    });
    """
    soup.head.append(logic)
    
if __name__ == "__main__":
    main()
