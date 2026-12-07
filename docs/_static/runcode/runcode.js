/* Runnable code cells: Python in the browser (Pyodide, in a Web Worker),
 * Fortran on Compiler Explorer (https://godbolt.org, gfortran). */
(function () {
  'use strict';
  const CFG = Object.assign({ pyodide: 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/', ce: 'https://godbolt.org' },
                            window.RUNCODE_CONFIG || {});

  function root() {
    const r = document.documentElement.dataset.content_root;
    if (r !== undefined) return r;
    if (window.DOCUMENTATION_OPTIONS && DOCUMENTATION_OPTIONS.URL_ROOT !== undefined) return DOCUMENTATION_OPTIONS.URL_ROOT;
    return './';
  }
  const codeURL = (rel) => root() + '_static/code/' + rel;
  const textCache = {};
  async function fetchText(rel) {
    if (!(rel in textCache)) {
      textCache[rel] = fetch(codeURL(rel)).then((r) => {
        if (!r.ok) throw new Error('cannot load ' + rel + ' (' + r.status + ')');
        return r.text();
      });
    }
    return textCache[rel];
  }
  function splitArgs(s) {
    const out = []; const re = /"([^"]*)"|'([^']*)'|(\S+)/g; let m;
    while ((m = re.exec(s || ''))) out.push(m[1] ?? m[2] ?? m[3]);
    return out;
  }

  /* ---------------------------------------------------------------- Python worker */
  let worker = null; let seq = 0; const handlers = {};
  function getWorker() {
    if (!worker) {
      worker = new Worker(root() + '_static/runcode/pyworker.js');
      worker.onmessage = (e) => { const h = handlers[e.data.id]; if (h) h(e.data); };
      worker.onerror = (e) => { for (const id in handlers) handlers[id]({ type: 'err', text: 'Worker error: ' + e.message + '\n' }); };
    }
    return worker;
  }
  function stopWorker() {
    if (worker) { worker.terminate(); worker = null; }
    for (const id in handlers) { handlers[id]({ type: 'err', text: '\nStopped.\n' }); handlers[id]({ type: 'done', ok: false }); }
  }

  async function runPython(cell, ui) {
    const rel = cell.dataset.file;
    const files = {}; let main = null;
    if (rel) {
      const deps = JSON.parse(cell.dataset.deps || '[]');
      for (const d of deps) files['/work/' + d] = await fetchText(d);
      files['/work/' + rel] = ui.source();
      main = '/work/' + rel;
    }
    const id = ++seq;
    return new Promise((resolve) => {
      handlers[id] = (m) => {
        if (m.type === 'status') ui.status(m.text);
        else if (m.type === 'out') ui.out(m.text);
        else if (m.type === 'err') ui.out(m.text, true);
        else if (m.type === 'fig') ui.fig(m.png);
        else if (m.type === 'done') { delete handlers[id]; resolve(m.ok); }
      };
      getWorker().postMessage({
        id, indexURL: CFG.pyodide, files, main,
        argv: splitArgs(ui.args()), code: rel ? '' : ui.source(), session: cell.dataset.session || ''
      });
    });
  }

  /* ---------------------------------------------------------------- Fortran via Compiler Explorer */
  let ceCompiler = null;
  async function compilerId() {
    if (ceCompiler) return ceCompiler;
    try {
      const cached = sessionStorage.getItem('rc-ce-compiler');
      if (cached) return (ceCompiler = JSON.parse(cached));
    } catch (e) { /* private mode */ }
    let best = { id: 'gfortran141', name: 'gfortran' };
    try {
      const r = await fetch(CFG.ce + '/api/compilers/fortran?fields=id,name,semver', { headers: { Accept: 'application/json' } });
      const list = await r.json();
      const g = list.filter((c) => /^x86-64 gfortran \d/.test(c.name) && /^\d/.test(c.semver || ''));
      g.sort((a, b) => String(b.semver).localeCompare(String(a.semver), undefined, { numeric: true }));
      if (g.length) best = { id: g[0].id, name: g[0].name };
    } catch (e) { /* keep fallback */ }
    try { sessionStorage.setItem('rc-ce-compiler', JSON.stringify(best)); } catch (e) { /* ignore */ }
    return (ceCompiler = best);
  }
  async function fortranSource(cell, ui) {
    const deps = JSON.parse(cell.dataset.deps || '[]');
    let src = '';
    for (const d of deps) src += '! ---------------- ' + d.split('/').pop() + '\n' + (await fetchText(d)) + '\n';
    if (deps.length) src += '! ---------------- ' + (cell.dataset.file || 'main').split('/').pop() + '\n';
    return src + ui.source();
  }
  function ceLink(source, comp, flags, args) {
    const state = {
      sessions: [{
        id: 1, language: 'fortran', source,
        compilers: [],
        executors: [{ compiler: { id: comp.id, libs: [], options: flags }, arguments: args, stdin: '' }]
      }]
    };
    const b64 = btoa(unescape(encodeURIComponent(JSON.stringify(state))));
    return CFG.ce + '/clientstate/' + encodeURIComponent(b64);
  }
  async function runFortran(cell, ui) {
    const source = await fortranSource(cell, ui);
    const comp = await compilerId();
    const flags = ui.flags(); const args = ui.args();
    ui.link(ceLink(source, comp, flags, args));
    ui.status('Compiling and running on Compiler Explorer (' + comp.name + ')…');
    const body = {
      source,
      options: {
        userArguments: flags,
        executeParameters: { args: splitArgs(args), stdin: '' },
        compilerOptions: { executorRequest: true, skipAsm: true },
        filters: { execute: true },
        tools: [], libraries: []
      },
      lang: 'fortran', allowStoreCodeDebug: true
    };
    let res;
    try {
      const r = await fetch(CFG.ce + '/api/compiler/' + comp.id + '/compile', {
        method: 'POST', headers: { 'Content-Type': 'application/json', Accept: 'application/json' },
        body: JSON.stringify(body), signal: ui.signal()
      });
      res = await r.json();
    } catch (e) {
      if (e.name === 'AbortError') { ui.out('\nStopped.\n', true); return false; }
      ui.out('Could not reach Compiler Explorer (' + e.message + ').\nUse "Open in Compiler Explorer" or compile locally:\n  gfortran ' + flags + ' file.f90 && ./a.out\n', true);
      return false;
    }
    const lines = (a) => (a || []).map((x) => x.text).join('\n');
    const exec = res.execResult || res;
    const build = exec.buildResult || res.buildResult || {};
    const bmsg = lines(build.stderr) || lines(build.stdout);
    if (build.code && build.code !== 0) {
      ui.out('Compilation failed:\n' + bmsg + '\n', true);
      return false;
    }
    if (bmsg.trim()) ui.out(bmsg + '\n', true);
    ui.out(lines(exec.stdout) + (exec.stdout && exec.stdout.length ? '\n' : ''));
    const err = lines(exec.stderr);
    if (err.trim()) ui.out(err + '\n', true);
    if (exec.timedOut) ui.out('\n(The run hit the Compiler Explorer time limit; reduce the problem size via the arguments, or run locally.)\n', true);
    if (exec.didExecute === false && !bmsg) ui.out('(Compiler Explorer did not execute the program.)\n', true);
    ui.out('\n[exit code ' + (exec.code ?? '?') + ']\n');
    return exec.code === 0;
  }

  /* ---------------------------------------------------------------- cell UI */
  function setup(cell) {
    const $ = (s) => cell.querySelector(s);
    const pre = $('.rc-code pre'); const ta = $('.rc-src');
    const original = ta.value;
    const outBox = $('.rc-out'); const stdout = $('.rc-stdout'); const figs = $('.rc-figs'); const status = $('.rc-status');
    const bRun = $('.rc-run'), bStop = $('.rc-stop'), bEdit = $('.rc-edit'), bReset = $('.rc-reset'), bCopy = $('.rc-copy');
    const dl = $('.rc-dl'); const expand = $('.rc-expand');
    let editing = false; let abort = null; let linkEl = null;

    if (dl) dl.href = codeURL(dl.dataset.path);
    if (expand) expand.onclick = () => { cell.classList.toggle('rc-open'); expand.textContent = cell.classList.contains('rc-open') ? 'Collapse' : expand.textContent.replace('Collapse', 'Show all lines'); };
    function autosize() { ta.style.height = 'auto'; ta.style.height = Math.min(ta.scrollHeight + 4, window.innerHeight * 0.8) + 'px'; }
    if (bEdit) bEdit.onclick = () => {
      editing = !editing;
      ta.hidden = !editing; $('.rc-code').hidden = editing; if (expand) expand.hidden = editing;
      bEdit.textContent = editing ? 'View' : 'Edit';
      if (editing) { autosize(); ta.focus(); }
    };
    ta.addEventListener('input', () => { if (bReset) bReset.hidden = ta.value === original; autosize(); });
    ta.addEventListener('keydown', (e) => {
      if (e.key === 'Tab') { e.preventDefault(); const s = ta.selectionStart; ta.setRangeText('    ', s, ta.selectionEnd, 'end'); }
      if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') { e.preventDefault(); if (bRun && !bRun.hidden) bRun.click(); }
    });
    if (bReset) bReset.onclick = () => { ta.value = original; bReset.hidden = true; autosize(); };
    bCopy.onclick = async () => {
      try { await navigator.clipboard.writeText(ta.value); bCopy.textContent = 'Copied'; }
      catch (e) { bCopy.textContent = 'Select & copy'; }
      setTimeout(() => (bCopy.textContent = 'Copy'), 1500);
    };

    const ui = {
      source: () => ta.value,
      args: () => { const i = $('.rc-args'); return i ? i.value : ''; },
      flags: () => { const i = $('.rc-flags'); return i ? i.value : ''; },
      status: (t) => { status.textContent = t; },
      out: (t, err) => {
        if (!t) return;
        const span = document.createElement('span'); if (err) span.className = 'rc-err';
        span.textContent = t; stdout.appendChild(span);
      },
      fig: (b64) => { const img = new Image(); img.src = 'data:image/png;base64,' + b64; img.alt = 'figure produced by the program'; figs.appendChild(img); },
      signal: () => abort && abort.signal,
      link: (href) => {
        if (!linkEl) { linkEl = document.createElement('a'); linkEl.className = 'rc-ce'; linkEl.target = '_blank'; linkEl.rel = 'noopener'; linkEl.textContent = 'Open in Compiler Explorer ↗'; outBox.appendChild(linkEl); }
        linkEl.href = href;
      }
    };

    if (bRun) bRun.onclick = async () => {
      outBox.hidden = false; stdout.textContent = ''; figs.textContent = ''; status.textContent = '';
      bRun.hidden = true; bStop.hidden = false; cell.classList.add('rc-running');
      const t0 = performance.now();
      abort = new AbortController();
      let ok = false;
      try {
        ok = cell.dataset.lang === 'python' ? await runPython(cell, ui) : await runFortran(cell, ui);
      } catch (e) { ui.out(String(e) + '\n', true); }
      const dt = ((performance.now() - t0) / 1000).toFixed(1);
      status.textContent = (ok ? 'Finished' : 'Finished with errors') + ' in ' + dt + ' s' +
        (cell.dataset.lang === 'python' ? ' (Python in your browser — slower than native Python).' : '.');
      bRun.hidden = false; bStop.hidden = true; cell.classList.remove('rc-running');
    };
    if (bStop) bStop.onclick = () => {
      if (cell.dataset.lang === 'python') stopWorker(); else if (abort) abort.abort();
    };
  }

  function init() { document.querySelectorAll('div.rc').forEach(setup); }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
