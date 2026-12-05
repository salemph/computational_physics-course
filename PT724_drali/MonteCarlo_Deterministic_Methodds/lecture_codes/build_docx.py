#!/usr/bin/env python3
"""Assemble the markdown chapters, inline code listings, and build the Word document."""
import os
import re
import subprocess
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

MD = '/home/claude/lec/md/'
OUT = '/home/claude/lec/out/'
files = ['00_front.md', '01_part0.md', '02_mc.md', '03_det.md', '04_prod.md',
         '05_compare.md', '06_appA.md', '07_appB.md', '08_appC.md', '09_bib.md']
PAGEBREAK = '\n```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```\n'


def include(m):
    path, lang = m.group(1), m.group(2)
    rel = path.replace('/home/claude/lec/code/', '')
    body = open(path).read().rstrip('\n')
    return f'\n**Listing — `{rel}`**\n\n```{lang}\n{body}\n```\n'


text = ''
for f in files:
    s = open(MD + f).read()
    s = re.sub(r'@@INCLUDE (\S+) (\S+)@@', include, s)
    s = s.replace('\\newpage', PAGEBREAK)
    text += s + '\n\n'
open(OUT + 'lectures.md', 'w').write(text)

# ---------------------------------------------------------------- reference document
ref = OUT + 'reference.docx'
with open(ref, 'wb') as fh:
    fh.write(subprocess.run(['pandoc', '--print-default-data-file', 'reference.docx'],
                            capture_output=True).stdout)
d = Document(ref)
BODY, HEAD, MONO = 'Cambria', 'Calibri', 'Consolas'
NAVY = RGBColor(0x0E, 0x3D, 0x7E)
st = d.styles
STY = {x.name.lower(): x for x in st}


def S(name):
    return STY.get(name.lower())


for name in ('Normal', 'Body Text', 'First Paragraph', 'Compact'):
    s = S(name)
    if s is not None:
        s.font.name = BODY
        s.font.size = Pt(11)
        pf = s.paragraph_format
        pf.space_after = Pt(6)
        pf.line_spacing = 1.12
for lvl, size in ((1, 18), (2, 14), (3, 12)):
    s = S(f'Heading {lvl}')
    s.font.name = HEAD
    s.font.size = Pt(size)
    s.font.bold = True
    s.font.color.rgb = NAVY
    s.paragraph_format.space_before = Pt(18 if lvl == 1 else 12)
    s.paragraph_format.space_after = Pt(6)
    s.paragraph_format.keep_with_next = True
for name in ('Title', 'Subtitle'):
    s = S(name)
    s.font.name = HEAD
    s.font.color.rgb = NAVY
S('Title').font.size = Pt(26)
S('Subtitle').font.size = Pt(14)
for name in ('Source Code', 'Verbatim Char'):
    s = S(name)
    if s is not None:
        s.font.name = MONO
        s.font.size = Pt(8)
for name in ('Caption', 'Image Caption', 'Table Caption'):
    s = S(name)
    if s is not None:
        s.font.name = BODY
        s.font.size = Pt(9.5)
        s.font.italic = True
        s.font.color.rgb = RGBColor(0x40, 0x40, 0x40)
for sec in d.sections:
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(2.2)
    sec.top_margin = sec.bottom_margin = Cm(2.2)
d.save(ref)

# ---------------------------------------------------------------- pandoc
docx = OUT + 'Lectures_MonteCarlo_Deterministic_Methods.docx'
subprocess.run(['pandoc', OUT + 'lectures.md', '-f', 'markdown+tex_math_dollars+raw_attribute',
                '-o', docx, '--reference-doc', ref, '--toc', '--toc-depth=2',
                '--highlight-style', 'tango', '--resource-path', '/home/claude/lec'], check=True)

# ---------------------------------------------------------------- post-processing
d = Document(docx)


def set_borders(tbl):
    tblPr = tbl._tbl.tblPr
    b = OxmlElement('w:tblBorders')
    for edge in ('top', 'bottom', 'insideH'):
        e = OxmlElement(f'w:{edge}')
        e.set(qn('w:val'), 'single'); e.set(qn('w:sz'), '4'); e.set(qn('w:color'), '9DB4D3')
        b.append(e)
    for edge in ('left', 'right', 'insideV'):
        e = OxmlElement(f'w:{edge}')
        e.set(qn('w:val'), 'nil')
        b.append(e)
    tblPr.append(b)


for t in d.tables:
    set_borders(t)
    for i, row in enumerate(t.rows):
        for cell in row.cells:
            for p in cell.paragraphs:
                p.paragraph_format.space_after = Pt(1)
                for r in p.runs:
                    r.font.size = Pt(9)
                    if i == 0:
                        r.font.bold = True
            if i == 0:
                tcPr = cell._tc.get_or_add_tcPr()
                shd = OxmlElement('w:shd')
                shd.set(qn('w:val'), 'clear'); shd.set(qn('w:color'), 'auto'); shd.set(qn('w:fill'), 'EAF2FC')
                tcPr.append(shd)

# page-number footer
for sec in d.sections:
    p = sec.footer.paragraphs[0] if sec.footer.paragraphs else sec.footer.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    for tag, txt in (('begin', None), (None, 'PAGE'), ('end', None)):
        if tag:
            fc = OxmlElement('w:fldChar'); fc.set(qn('w:fldCharType'), tag); run._r.append(fc)
        else:
            it = OxmlElement('w:instrText'); it.set(qn('xml:space'), 'preserve'); it.text = txt; run._r.append(it)
    run.font.size = Pt(9)
uf = OxmlElement('w:updateFields'); uf.set(qn('w:val'), 'true')
d.settings.element.append(uf)            # Word refreshes the table of contents on opening
d.save(docx)
print('written', docx)
