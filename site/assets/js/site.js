/* ---------------------------------------------------------------------------
   site.js — global behaviour for the custom HTML shell
   (course landing pages and per-lesson documentation pages)
   ---------------------------------------------------------------------------
   Features, in load order:
     1. Mobile navigation toggle (.header .toggle  →  .header .links)
     2. Pagefind search — initialises only if #docs-search exists
     3. Scrollspy for the right-rail "On this page" TOC
     4. Copy button on every <pre> code block
     5. Rel + target on external links
     6. Reading-progress bar at the top of the page
   --------------------------------------------------------------------------- */
(function () {
  "use strict";

  /* 1 -------------------------------------------------------------- */
  function initNavToggle() {
    const btn = document.querySelector(".header .toggle");
    const links = document.querySelector(".header .links");
    if (!btn || !links) return;

    const close = () => {
      btn.setAttribute("aria-expanded", "false");
      links.classList.remove("is-open");
      btn.textContent = "☰";
    };

    btn.addEventListener("click", (e) => {
      e.stopPropagation();
      const open = btn.getAttribute("aria-expanded") === "true";
      btn.setAttribute("aria-expanded", String(!open));
      links.classList.toggle("is-open", !open);
      btn.textContent = open ? "☰" : "✕";
    });

    document.addEventListener("click", (e) => {
      if (!btn.contains(e.target) && !links.contains(e.target)) close();
    });
  }

  /* 2 -------------------------------------------------------------- */
  function initSearch() {
    const el = document.getElementById("docs-search");
    if (!el || typeof window.PagefindUI !== "function") return;
    new window.PagefindUI({
      element: "#docs-search",
      showSubResults: true,
      showImages: false,
      resetStyles: false,
    });
  }

  /* 3 -------------------------------------------------------------- */
  function initScrollspy() {
    const toc = document.querySelector(".docs-toc");
    if (!toc) return;
    const links = Array.from(toc.querySelectorAll('a[href^="#"]'));
    if (!links.length) return;

    const sections = links
      .map((a) => document.getElementById(a.getAttribute("href").slice(1)))
      .filter(Boolean);
    if (!sections.length) return;

    const setActive = (id) => {
      links.forEach((a) =>
        a.classList.toggle("active", a.getAttribute("href") === "#" + id)
      );
    };

    const observer = new IntersectionObserver(
      (entries) => {
        const visible = entries
          .filter((e) => e.isIntersecting)
          .sort((a, b) => a.boundingClientRect.top - b.boundingClientRect.top);
        if (visible[0]) setActive(visible[0].target.id);
      },
      { rootMargin: "-88px 0px -70% 0px", threshold: 0 }
    );
    sections.forEach((s) => observer.observe(s));
  }

  /* 4 -------------------------------------------------------------- */
  function initCopyButtons() {
    document.querySelectorAll("pre").forEach((pre) => {
      if (pre.parentElement && pre.parentElement.classList.contains("copy-wrap")) return;
      const wrap = document.createElement("div");
      wrap.className = "copy-wrap";
      pre.parentNode.insertBefore(wrap, pre);
      wrap.appendChild(pre);

      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "copy-btn";
      btn.setAttribute("aria-label", "Copy code");
      btn.textContent = "Copy";

      btn.addEventListener("click", async () => {
        try {
          await navigator.clipboard.writeText(pre.innerText);
          btn.textContent = "Copied";
        } catch {
          btn.textContent = "Failed";
        }
        setTimeout(() => (btn.textContent = "Copy"), 1400);
      });
      wrap.appendChild(btn);
    });
  }

  /* 5 -------------------------------------------------------------- */
  function initExternalLinks() {
    const here = location.hostname;
    document.querySelectorAll('a[href^="http"]').forEach((a) => {
      try {
        if (new URL(a.href).hostname !== here) {
          a.setAttribute("rel", "noopener noreferrer");
          a.setAttribute("target", "_blank");
        }
      } catch (_) { /* ignore malformed href */ }
    });
  }

  /* 6 -------------------------------------------------------------- */
  function initReadingProgress() {
    const bar = document.createElement("div");
    bar.className = "reading-progress";
    bar.setAttribute("aria-hidden", "true");
    document.body.appendChild(bar);

    const update = () => {
      const h = document.documentElement;
      const max = h.scrollHeight - h.clientHeight;
      const pct = max > 0 ? (h.scrollTop / max) * 100 : 0;
      bar.style.width = Math.min(100, Math.max(0, pct)) + "%";
    };
    window.addEventListener("scroll", update, { passive: true });
    window.addEventListener("resize", update, { passive: true });
    update();
  }

  /* boot ----------------------------------------------------------- */
  document.addEventListener("DOMContentLoaded", () => {
    initNavToggle();
    initSearch();
    initScrollspy();
    initCopyButtons();
    initExternalLinks();
    initReadingProgress();
  });
})();

// --- Interactive Python (Pyodide) Logic ---
document.addEventListener("DOMContentLoaded", async () => {
  // Only load Pyodide if there are Python blocks on the page
  const pyBlocks = document.querySelectorAll("pre code.language-python");
  if (pyBlocks.length === 0) return;

  // Load Pyodide dynamically
  const script = document.createElement("script");
  script.src = "https://cdn.jsdelivr.net/pyodide/v0.25.0/full/pyodide.js";
  script.onload = async () => {
    const pyodide = await loadPyodide();
    
    pyBlocks.forEach((block) => {
      const pre = block.parentElement;
      const container = document.createElement("div");
      container.className = "interactive-code-container";
      
      const textarea = document.createElement("textarea");
      textarea.value = block.innerText;
      container.appendChild(textarea);
      
      const btn = document.createElement("button");
      btn.innerText = "▶ Run Python";
      btn.className = "run-btn";
      container.appendChild(btn);
      
      const output = document.createElement("div");
      output.className = "code-output";
      container.appendChild(output);
      
      pre.replaceWith(container);
      
      // CodeMirror initialization
      const editor = CodeMirror.fromTextArea(textarea, {
        mode: "python",
        lineNumbers: true,
        viewportMargin: Infinity
      });
      
      btn.addEventListener("click", async () => {
        btn.innerText = "Running...";
        btn.disabled = true;
        output.innerHTML = "";
        try {
          await pyodide.loadPackage("matplotlib");
          await pyodide.runPythonAsync(`
            import matplotlib
            matplotlib.use("module://matplotlib_pyodide.wasm_backend")
            import matplotlib.pyplot as plt
            import sys, io
            _buf = io.StringIO()
            sys.stdout = _buf
          `);
          
          await pyodide.runPythonAsync(editor.getValue());
          
          const result = await pyodide.runPythonAsync(`
            sys.stdout = sys.__stdout__
            _buf.getvalue()
          `);
          
          output.innerHTML = `<pre>${result}</pre>`;
          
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
  };
  document.head.appendChild(script);
});