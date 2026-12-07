/* Pyodide worker for the runnable course cells.
 * Messages in : {id, indexURL, files:{path:text}, main, argv, code, session}
 * Messages out: {id, type:'status'|'out'|'err'|'fig'|'done', text|png|ok}
 */
let pyReady = null;
let current = 0;

function post(type, extra) { self.postMessage(Object.assign({ id: current, type }, extra)); }

async function boot(indexURL) {
  if (!pyReady) {
    post('status', { text: 'Loading Python (Pyodide)… the first run downloads the interpreter once and is cached afterwards.' });
    importScripts(indexURL + 'pyodide.js');
    pyReady = loadPyodide({ indexURL }).then(async (py) => {
      await py.runPythonAsync(`
import os, sys, io, base64, glob, runpy, traceback
os.environ["MPLBACKEND"] = "Agg"
_rc_sessions = {}

def _rc_figures():
    out = []
    if "matplotlib.pyplot" in sys.modules:
        plt = sys.modules["matplotlib.pyplot"]
        for n in plt.get_fignums():
            buf = io.BytesIO()
            plt.figure(n).savefig(buf, format="png", dpi=90, bbox_inches="tight")
            out.append(base64.b64encode(buf.getvalue()).decode())
        plt.close("all")
    return out

def _rc_purge(root="/work"):
    for name, mod in list(sys.modules.items()):
        f = getattr(mod, "__file__", None) or ""
        if f.startswith(root):
            del sys.modules[name]

def _rc_run_file(main, argv):
    _rc_purge()
    folder = os.path.dirname(main)
    os.chdir(folder)
    before = {p: os.path.getmtime(p) for p in glob.glob("*.png")}
    sys.argv = [main] + list(argv)
    if folder not in sys.path:
        sys.path.insert(0, folder)
    try:
        runpy.run_path(main, run_name="__main__")
    except SystemExit:
        pass
    except BaseException:
        traceback.print_exc()
    pngs = []
    for p in sorted(glob.glob("*.png")):
        if p not in before or os.path.getmtime(p) != before[p]:
            with open(p, "rb") as fh:
                pngs.append(base64.b64encode(fh.read()).decode())
    if "matplotlib.pyplot" in sys.modules:
        sys.modules["matplotlib.pyplot"].close("all")
    return pngs

def _rc_run_cell(code, session):
    ns = _rc_sessions.setdefault(session or "default", {"__name__": "__main__"})
    try:
        exec(compile(code, "<cell>", "exec"), ns)
    except BaseException:
        traceback.print_exc()
    return _rc_figures()
`);
      return py;
    });
  }
  return pyReady;
}

function mkdirs(py, path) {
  const parts = path.split('/').slice(1, -1);
  let cur = '';
  for (const p of parts) {
    cur += '/' + p;
    try { py.FS.mkdir(cur); } catch (e) { /* exists */ }
  }
}

self.onmessage = async (ev) => {
  const msg = ev.data;
  current = msg.id;
  try {
    const py = await boot(msg.indexURL);
    py.setStdout({ batched: (s) => post('out', { text: s + '\n' }) });
    py.setStderr({ batched: (s) => post('err', { text: s + '\n' }) });
    let sources = msg.code || '';
    for (const [path, text] of Object.entries(msg.files || {})) {
      mkdirs(py, path);
      py.FS.writeFile(path, text);
      if (path.endsWith('.py')) sources += '\n' + text;
    }
    post('status', { text: 'Loading packages…' });
    await py.loadPackagesFromImports(sources, { messageCallback: () => {}, errorCallback: () => {} });
    post('status', { text: 'Running…' });
    let figs;
    if (msg.main) {
      figs = py.globals.get('_rc_run_file')(msg.main, py.toPy(msg.argv || []));
    } else {
      figs = py.globals.get('_rc_run_cell')(msg.code, msg.session || '');
    }
    const list = figs.toJs ? figs.toJs() : figs;
    for (const b64 of list) post('fig', { png: b64 });
    if (figs.destroy) figs.destroy();
    post('done', { ok: true });
  } catch (e) {
    post('err', { text: String(e) + '\n' });
    post('done', { ok: false });
  }
};
