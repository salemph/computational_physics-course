#!/usr/bin/env python3
"""One-time conversion of the Monte Carlo / deterministic lecture notes (Word) to
Markdown, so that all three courses are built from plain-text manuscripts.

    python3 scripts/convert_mc_docx.py Lectures_MonteCarlo_Deterministic_Methods.docx

Writes lecture/MonteCarlo_Deterministic_Methods/manuscript/mc_course.md (+ media/).
The manuscript uses the same conventions as the Numerov and Special-Functions
manuscripts: pandoc-style figures  ![caption](path){width=..}  and the code
placeholder  {{CODE:lang:relative/path}}  that scripts/build_docs.py turns into a
runnable cell.  After this conversion the Markdown file is the source of truth.
"""
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / 'lecture' / 'MonteCarlo_Deterministic_Methods' / 'manuscript'
CODE_REL = '../lecture_codes/code/'          # code tree relative to the manuscript

FORMAT = ('markdown-grid_tables-multiline_tables-simple_tables+pipe_tables-raw_html'
          '-native_divs-native_spans-bracketed_spans-link_attributes-smart+tex_math_dollars')

# full programs shown (and runnable) in the "(d) Codes" section of each chapter
RUN_IN_CHAPTER = {
    '1.4': ['mc/mc_keff', 'mc/mc_fixed', 'mc/vmc_h'],
    '2.4': ['det/sn_slab', 'det/diff1d', 'det/cp_slab', 'det/fd_hydrogen'],
    '3.4': ['rec/rec_demo'],
    '4.4': ['res/resonance'],
    '5.4': ['iter/iter_demo'],
    '6.4': ['conv/conv_demo'],
}


def math_fix(m):
    s = m.group(0)
    s = s.replace(r'\ mod\ ', r' \bmod ')
    s = re.sub(r'(?<![\\A-Za-z])Var(?=\\left|\b)', r'\\operatorname{Var}', s)
    s = re.sub(r'(?<![\\A-Za-z])diag(?=\\left|\b)', r'\\operatorname{diag}', s)
    s = re.sub(r'(?<![\\A-Za-z])(ln|exp|cos|sin|tan|arctan|log|det)(?=[\\(0-9{ ]|[A-Z])', r'\\\1 ', s)
    s = s.replace(r'\mathcal{l}', r'\ell')
    # equation numbers written as  \quad\quad(1.4)  at the end of a display -> \tag
    s = re.sub(r'(?:\\quad)+\s*\((\d+\.\d+|[A-C]\.\d+)\)\s*(\$\$)$', r' \\tag{\1}\2', s)
    return s


def convert(docx):
    tmp = pathlib.Path(tempfile.mkdtemp())
    subprocess.run(['pandoc', str(docx), '-f', 'docx', '-t', FORMAT, '--wrap=none',
                    f'--extract-media={tmp}', '-o', str(tmp / 'mc.md')], check=True)
    md = (tmp / 'mc.md').read_text()

    # ---- drop the Word table of contents
    md = re.sub(r'^# Table of Contents.*?(?=^# )', '', md, flags=re.S | re.M)
    md = re.sub(r'\s*\{#[^}]*\}\s*$', '', md, flags=re.M)          # heading attributes

    # ---- math clean-up (display first, then inline)
    md = re.sub(r'\$\$.+?\$\$', math_fix, md, flags=re.S)
    md = re.sub(r'(?<!\$)\$(?!\$)[^$\n]+?\$', math_fix, md)

    # ---- corrections found in the mathematical review ---------------------------
    # (1.4): with S^(g+1) = F L^-1 S^(g) / k^(g) the eigenvalue estimate is
    #        k^(g+1) = <F L^-1 S^(g)>/<S^(g)>  (= k^(g) <S^(g+1)>/<S^(g)>);
    #        the extra factor k^(g) in the Word version was wrong.
    md = md.replace(r'k^{(g + 1)} = k^{(g)}\frac{\langle FL^{- 1}S^{(g)}\rangle}{\langle S^{(g)}\rangle}',
                    r'k^{(g + 1)} = \frac{\langle FL^{- 1}S^{(g)}\rangle}{\langle S^{(g)}\rangle} = k^{(g)}\frac{\langle S^{(g + 1)}\rangle}{\langle S^{(g)}\rangle}')
    # (1.10): the formula holds for the symmetric modes only -> say so.
    note = ('\n\n*Note.* Eq. (1.10) is the dominance ratio among the modes that are **symmetric** about the '
            'mid-plane, the ones excited by a symmetric starting source. The antisymmetric mode $\\sin(2B_0x)$ has '
            '$k_1/k_0 = (1+L^2B_0^2)/(1+4L^2B_0^2)$; it is absent at the start but is fed by the statistical noise, '
            'so it governs the generation-to-generation correlation of a long Monte Carlo run.')
    md = re.sub(r'(DR = \\frac\{k_\{1\}\}\{k_\{0\}\} = .*?\$\$)', lambda m: m.group(1) + note, md, count=1, flags=re.S)

    # ---- figures: image + duplicated caption paragraph -> pandoc figure with width
    def fig(m):
        cap, path = m.group(1), m.group(2)
        name = pathlib.Path(path).name
        return f'![{cap}](media/{name}){{width=80%}}\n'
    md = re.sub(r'!\[([^\]]*)\]\(([^)]+)\)\n\n([^\n]+)\n', lambda m: fig(m), md)

    # ---- indented code blocks -> fenced
    lines, out, i = md.split('\n'), [], 0
    while i < len(lines):
        if lines[i].startswith('    ') and (i == 0 or lines[i - 1].strip() == '') and lines[i].strip():
            j, block = i, []
            def continues(j):
                if lines[j].startswith('    '):
                    return True
                if lines[j].strip() == '':
                    k = j
                    while k < len(lines) and lines[k].strip() == '':
                        k += 1
                    return k < len(lines) and lines[k].startswith('    ')
                return False
            while j < len(lines) and continues(j):
                block.append(lines[j][4:]); j += 1
            txt = '\n'.join(block)
            lang = 'text'
            if re.search(r'^\s*(def |import |for .* in |while |if .*:$|print\(|[a-z_]+ = )', txt, re.M):
                lang = 'python'
            if re.search(r'^\s*(program|module|subroutine|function|integer|real\(|do |end do|call )', txt, re.M | re.I):
                lang = 'fortran'
            if re.search(r'^\s*(gfortran|python3|cmake|make|mcnp6|openmc|conda|pip|scalerte|export|\./)', txt, re.M):
                lang = 'bash'
            out += [f'```{lang}', txt, '```']
            i = j
        else:
            out.append(lines[i]); i += 1
    md = '\n'.join(out)

    # ---- Appendix C: listings -> placeholders of the real (corrected) source files
    def listing(m):
        rel = m.group(1)
        ext = pathlib.Path(rel).suffix
        lang = {'.py': 'python', '.f90': 'fortran', '.F90': 'fortran'}.get(ext, 'text')
        return f'**Listing —** `{rel}`\n\n{{{{CODE:{lang}:{CODE_REL}{rel}}}}}\n'
    md = re.sub(r'\*\*Listing (?:---|—)\*\* `([^`]+)`\s*\n\n```[a-z]*\n.*?\n```\n', listing, md, flags=re.S)

    # ---- runnable full programs at the end of each "(d) Codes" section
    for sec, progs in RUN_IN_CHAPTER.items():
        pat = re.compile(r'(^## ' + re.escape(sec) + r' .*?)(?=^## )', re.S | re.M)
        def add(m, progs=progs):
            block = '\n### Run the complete programs\n\nThe complete programs of this chapter, as listed in Appendix C. ' \
                    'Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); ' \
                    'press **Edit** to change parameters first.\n\n'
            for p in progs:
                for ext, lang in (('.py', 'python'), ('.f90', 'fortran')):
                    f = ROOT / 'lecture/MonteCarlo_Deterministic_Methods/lecture_codes/code' / (p + ext)
                    if f.exists():
                        block += f'{{{{CODE:{lang}:{CODE_REL}{p}{ext}}}}}\n\n'
            return m.group(1).rstrip() + '\n\n' + block
        md = pat.sub(add, md, count=1)

    md = re.sub(r'\n{3,}', '\n\n', md).strip() + '\n'
    header = ('---\ntitle: "Monte Carlo and Deterministic Methods"\n'
              'subtitle: "Neutron transport and the hydrogen atom — theory, Python 3 and Fortran 90 codes, '
              'verification, convergence and production codes"\n---\n\n')

    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'mc_course.md').write_text(header + md)
    media = OUT / 'media'
    if media.exists():
        shutil.rmtree(media)
    media.mkdir()
    for f in (tmp / 'media').glob('*'):
        shutil.copy(f, media / f.name)
    print('written', OUT / 'mc_course.md')


if __name__ == '__main__':
    convert(pathlib.Path(sys.argv[1]))
