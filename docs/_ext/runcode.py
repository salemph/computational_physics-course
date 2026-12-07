"""runcode -- runnable Python / Fortran cells for the course pages.

MyST usage::

    ```{runcode} python
    :file: numerov/python/p1_free_particle.py     # path below docs/_static/code/
    ```

    ```{runcode} python
    :session: lesson                                # cells of one page share their variables
    print("inline code")
    ```

Options
  file     source file below ``_static/code`` (embedded at build time, fetched at run time)
  output   reference output file below ``_static/code`` ("none" to suppress);
           found automatically as <stem>_output.txt or <prefix>_output.txt
  deps     extra files to load (comma separated); imports / ``use`` modules / data
           files named in the source are detected automatically
  flags    Fortran compiler flags   (default ``-O2 -ffp-contract=off``)
  args     command-line arguments   (default: none -> the program's documented example)
  session  run inline code in a persistent namespace shared by cells with the same name
  norun    show the listing only (production-code inputs, scripts needing unavailable libraries)

Python runs in the browser with Pyodide (WebAssembly; NumPy, SciPy, Matplotlib and mpmath
are available).  Fortran is compiled and executed by the public Compiler Explorer service
(gfortran).  Both buttons fall back gracefully: the code can always be copied or downloaded.
"""
import html
import json
import pathlib
import re

from docutils import nodes
from docutils.parsers.rst import directives
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import get_lexer_by_name
from sphinx.util.docutils import SphinxDirective

LANG_LABEL = {'python': 'Python 3', 'fortran': 'Fortran', 'text': 'Input file', 'bash': 'Shell', 'cpp': 'C++'}
RUNNABLE = {'python', 'fortran'}
DATA_EXT = ('dat', 'txt', 'csv', 'json')


def _code_root(srcdir):
    return pathlib.Path(srcdir) / '_static' / 'code'


def _index(root, top):
    """All files of one course code tree, relative to the code root."""
    base = root / top
    return [p.relative_to(root).as_posix() for p in base.rglob('*') if p.is_file()]


def _python_deps(root, rel, files, seen):
    path = root / rel
    src = path.read_text(errors='replace')
    names = set()
    for m in re.finditer(r'^\s*from\s+([\w.]+)\s+import|^\s*import\s+([\w., ]+)', src, re.M):
        if m.group(1):
            names.add(m.group(1).split('.')[0])
        else:
            for part in m.group(2).split(','):
                names.add(part.strip().split(' ')[0].split('.')[0])
    out = []
    for n in sorted(names):
        cands = [f for f in files if f.endswith('/' + n + '.py')]
        # prefer the same directory, then siblings
        cands.sort(key=lambda f: (pathlib.PurePosixPath(f).parent != pathlib.PurePosixPath(rel).parent, len(f)))
        if cands and cands[0] not in seen and cands[0] != rel:
            seen.add(cands[0])
            out.append(cands[0])
            out += _python_deps(root, cands[0], files, seen)
    out += _data_deps(root, rel, src, seen)
    return out


def _data_deps(root, rel, src, seen):
    out = []
    folder = pathlib.PurePosixPath(rel).parent
    for m in re.finditer(r"""['"]([\w./-]+\.(?:%s))['"]""" % '|'.join(DATA_EXT), src):
        cand = (folder / m.group(1)).as_posix()
        cand = str(pathlib.PurePosixPath(*[p for p in pathlib.PurePosixPath(cand).parts]))
        norm = pathlib.Path(root / cand).resolve()
        try:
            r = norm.relative_to(root.resolve()).as_posix()
        except ValueError:
            continue
        if norm.is_file() and r not in seen and r != rel:
            seen.add(r)
            out.append(r)
    return out


def _fortran_deps(root, rel, files):
    src = (root / rel).read_text(errors='replace')
    mods = re.findall(r'^\s*use\s+(\w+)', src, re.M | re.I)
    defined = set(m.lower() for m in re.findall(r'^\s*module\s+(?!procedure)(\w+)', src, re.M | re.I))
    out = []
    for mod in mods:
        if mod.lower() in defined or mod.lower() in ('iso_fortran_env', 'iso_c_binding', 'ieee_arithmetic'):
            continue
        for f in files:
            if f.lower().endswith(('.f90', '.f95', '.f03', '.f08')) and f != rel:
                if re.search(r'^\s*module\s+%s\b' % mod, (root / f).read_text(errors='replace'), re.M | re.I):
                    if f not in out:
                        out.insert(0, f)
                    break
    return out


def _reference_output(root, rel):
    p = pathlib.PurePosixPath(rel)
    stem = p.stem
    cands = [p.parent / f'{stem}_output.txt']
    m = re.match(r'^(p\d+|ch\d+|ex\d+(?:_\d+)?)_', stem + '_')
    if m and not stem.endswith('_plot'):
        cands.append(p.parent / f'{m.group(1)}_output.txt')
    for c in cands:
        if (root / c).is_file():
            return c.as_posix()
    return None


class RunCode(SphinxDirective):
    required_arguments = 1
    optional_arguments = 0
    has_content = True
    option_spec = {
        'file': directives.unchanged_required,
        'output': directives.unchanged,
        'deps': directives.unchanged,
        'flags': directives.unchanged,
        'args': directives.unchanged,
        'session': directives.unchanged,
        'norun': directives.flag,
        'title': directives.unchanged,
    }

    def run(self):
        lang = self.arguments[0].lower()
        root = _code_root(self.env.srcdir)
        rel = self.options.get('file')
        if rel:
            path = root / rel
            if not path.is_file():
                raise self.error(f'runcode: file not found: {path}')
            code = path.read_text(errors='replace').rstrip('\n')
            self.env.note_dependency(str(path))
            name = path.name
        else:
            code = '\n'.join(self.content)
            name = self.options.get('title', '')

        runnable = lang in RUNNABLE and 'norun' not in self.options
        deps = []
        if rel and runnable:
            files = _index(root, pathlib.PurePosixPath(rel).parts[0])
            if lang == 'python':
                deps = _python_deps(root, rel, files, {rel})
            else:
                deps = _fortran_deps(root, rel, files)
        if self.options.get('deps'):
            deps += [d.strip() for d in self.options['deps'].split(',') if d.strip()]

        ref = None
        if rel:
            o = self.options.get('output')
            if o and o != 'none':
                ref = o
            elif o is None:
                ref = _reference_output(root, rel)
        ref_text = (root / ref).read_text(errors='replace').rstrip() if ref else None

        try:
            lexer = get_lexer_by_name({'text': 'text'}.get(lang, lang))
        except Exception:
            lexer = get_lexer_by_name('text')
        if rel and lang == 'text':
            ext = pathlib.Path(rel).suffix.lower()
            lexer = get_lexer_by_name({'.cc': 'cpp', '.hh': 'cpp', '.txt': 'cmake', '.py': 'python'}.get(ext, 'text'))
        hl = highlight(code, lexer, HtmlFormatter(nowrap=True))
        nlines = code.count('\n') + 1

        attrs = {
            'data-lang': lang,
            'data-file': rel or '',
            'data-deps': json.dumps(deps),
            'data-flags': self.options.get('flags', '-O2 -ffp-contract=off' if lang == 'fortran' else ''),
            'data-args': self.options.get('args', ''),
            'data-session': self.options.get('session', ''),
            'data-runnable': '1' if runnable else '0',
        }
        attr_html = ' '.join(f'{k}="{html.escape(v, quote=True)}"' for k, v in attrs.items())
        label = LANG_LABEL.get(lang, lang)
        tall = ' rc-tall' if nlines > 30 else ''
        parts = [f'<div class="rc{tall}" {attr_html}>',
                 '<div class="rc-head">',
                 f'<span class="rc-name">{html.escape(name)}</span>' if name else '<span class="rc-name"></span>',
                 f'<span class="rc-lang rc-lang-{lang}">{label}</span>',
                 '<span class="rc-spacer"></span>']
        if runnable:
            parts.append('<button class="rc-btn rc-run" title="Run this program">&#9654; Run</button>'
                         '<button class="rc-btn rc-stop" title="Stop" hidden>&#9632; Stop</button>'
                         '<button class="rc-btn rc-edit" title="Edit the code before running">Edit</button>'
                         '<button class="rc-btn rc-reset" title="Restore the original code" hidden>Reset</button>')
        parts.append('<button class="rc-btn rc-copy" title="Copy to clipboard">Copy</button>')
        if rel:
            parts.append(f'<a class="rc-btn rc-dl" data-path="{html.escape(rel)}" download="{html.escape(name)}" title="Download the file">Download</a>')
        parts.append('</div>')
        if runnable:
            opt = ''
            if lang == 'fortran':
                opt += ('<label>flags <input class="rc-flags" spellcheck="false" value="%s"></label>'
                        % html.escape(attrs['data-flags'], quote=True))
            if rel:
                opt += ('<label>arguments <input class="rc-args" spellcheck="false" placeholder="(none: run the documented example)" value="%s"></label>'
                        % html.escape(attrs['data-args'], quote=True))
            if opt:
                parts.append(f'<div class="rc-opts">{opt}</div>')
        parts.append(f'<div class="rc-code"><pre class="highlight">{hl}</pre></div>')
        if nlines > 30:
            parts.append(f'<button class="rc-expand">Show all {nlines} lines</button>')
        parts.append(f'<textarea class="rc-src" hidden spellcheck="false">{html.escape(code)}</textarea>')
        parts.append('<div class="rc-out" hidden><div class="rc-status"></div><pre class="rc-stdout"></pre><div class="rc-figs"></div></div>')
        if ref_text is not None:
            parts.append('<details class="rc-ref"><summary>Reference output (recorded with the repository code)</summary>'
                         f'<pre>{html.escape(ref_text)}</pre></details>')
        parts.append('</div>')
        return [nodes.raw('', '\n'.join(parts), format='html')]


def setup(app):
    app.add_directive('runcode', RunCode)
    app.add_css_file('runcode/runcode.css')
    app.add_js_file('runcode/runcode.js', defer='defer')
    app.add_config_value('runcode_pyodide_url', 'https://cdn.jsdelivr.net/pyodide/v0.26.4/full/', 'html')
    app.add_config_value('runcode_ce_url', 'https://godbolt.org', 'html')

    def add_config(app, pagename, templatename, context, doctree):
        cfg = {'pyodide': app.config.runcode_pyodide_url, 'ce': app.config.runcode_ce_url}
        context.setdefault('metatags', '')
        context['metatags'] += f'\n<script>window.RUNCODE_CONFIG = {json.dumps(cfg)};</script>'
    app.connect('html-page-context', add_config)
    return {'version': '1.0', 'parallel_read_safe': True, 'parallel_write_safe': True}
