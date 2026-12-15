import os
_LEC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # lecture_codes/ (portable, no absolute paths)
#!/usr/bin/env python3
"""Assemble the markdown chapters, inline code listings, and build the Word document.
Styling mirrors the earlier volumes of the course (Numerov / special-functions notes):
Calibri throughout, blue headings (#1C5CAB), each chapter on a new page, shaded code
boxes in Consolas, full-grid tables with shaded headers, centred figures, page numbers."""
import re
import subprocess
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

MD = os.path.join(_LEC, 'md/')
OUT = os.path.join(_LEC, 'out/')
files = ['00_front.md', '01_part0.md', '02_mc.md', '03_det.md', '04a_rec.md', '04b_res.md',
         '04c_iter.md', '04d_conv.md', '04_prod.md',
         '05_compare.md', '06_appA.md', '07_appB.md', '08_appC.md', '09_bib.md']


def include(m):
    path, lang = m.group(1), m.group(2)
    rel = path.replace(os.path.join(_LEC, 'code/'), '')
    body = open(path).read().rstrip('\n')
    return f'\n**Listing — `{rel}`**\n\n```{lang}\n{body}\n```\n'


text = ''
for f in files:
    s = open(MD + f).read()
    s = re.sub(r'@@INCLUDE (\S+) (\S+)@@', include, s)
    s = s.replace('\\newpage', '')          # chapters start on a new page via the Heading 1 style
    text += s + '\n\n'
open(OUT + 'lectures.md', 'w').write(text)

raw = OUT + 'raw.docx'
subprocess.run(['pandoc', OUT + 'lectures.md', '-f', 'markdown+tex_math_dollars+raw_attribute',
                '-o', raw, '--toc', '--toc-depth=2', '--highlight-style', 'tango',
                '--resource-path', str(Path(__file__).resolve().parents[2])], check=True)

# ---------------------------------------------------------------- styling
d = Document(raw)
BLUE = RGBColor(0x1C, 0x5C, 0xAB)

for sec in d.sections:
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.left_margin = sec.right_margin = Cm(2.2)
    sec.top_margin = sec.bottom_margin = Cm(2.0)
    p = sec.footer.paragraphs[0]
    p.alignment = 1
    run = p.add_run()
    for t, txt in (('begin', None), (None, 'PAGE'), ('end', None)):
        if t:
            e = OxmlElement('w:fldChar'); e.set(qn('w:fldCharType'), t); run._r.append(e)
        else:
            e = OxmlElement('w:instrText'); e.set(qn('xml:space'), 'preserve'); e.text = txt; run._r.append(e)
    run.font.size = Pt(9)


def setfont(style, name, size=None, color=None, bold=None):
    f = style.font
    f.name = name
    rpr = style.element.get_or_add_rPr()
    rf = rpr.find(qn('w:rFonts'))
    if rf is None:
        rf = OxmlElement('w:rFonts'); rpr.append(rf)
    for a in ('w:ascii', 'w:hAnsi', 'w:cs', 'w:eastAsia'):
        rf.set(qn(a), name)
    for a in ('w:asciiTheme', 'w:hAnsiTheme', 'w:cstheme', 'w:eastAsiaTheme'):
        if rf.get(qn(a)) is not None:
            del rf.attrib[qn(a)]
    if size: f.size = Pt(size)
    if color is not None: f.color.rgb = color
    if bold is not None: f.bold = bold


ST = {s.name.lower(): s for s in d.styles}
S = lambda n: ST.get(n.lower())

for nm in ('Normal', 'Body Text', 'First Paragraph', 'Compact'):
    s = S(nm)
    if s is not None:
        setfont(s, 'Calibri', 11)
        s.paragraph_format.space_after = Pt(6)
        s.paragraph_format.line_spacing = 1.12
setfont(S('Title'), 'Calibri', 26, BLUE, True)
setfont(S('Subtitle'), 'Calibri', 13, RGBColor(0x55, 0x55, 0x55), False)
for nm in ('Author', 'Date'):
    if S(nm) is not None:
        setfont(S(nm), 'Calibri', 11, RGBColor(0x55, 0x55, 0x55))
for lvl, size in ((1, 18), (2, 14), (3, 12)):
    s = S(f'Heading {lvl}')
    setfont(s, 'Calibri', size, BLUE, True)
    s.paragraph_format.space_before = Pt(16 if lvl == 1 else 12)
    s.paragraph_format.space_after = Pt(6)
    s.paragraph_format.keep_with_next = True
    if lvl == 1:
        s.paragraph_format.page_break_before = True
if S('TOC Heading') is not None:
    setfont(S('TOC Heading'), 'Calibri', 18, BLUE, True)
s = S('Source Code')
if s is not None:
    s.paragraph_format.space_after = Pt(0)
    s.paragraph_format.line_spacing = 1.0
    pPr = s.element.get_or_add_pPr()
    shd = OxmlElement('w:shd'); shd.set(qn('w:val'), 'clear'); shd.set(qn('w:fill'), 'F4F6F9')
    pPr.append(shd)
for s in d.styles:
    if s.name in ('Verbatim Char',) or s.name.endswith('Tok'):
        setfont(s, 'Consolas', 7.5)
for nm in ('Image Caption', 'Table Caption', 'Caption'):
    s = S(nm)
    if s is not None:
        setfont(s, 'Calibri', 9.5, RGBColor(0x44, 0x44, 0x44))
        s.font.italic = True
        s.paragraph_format.space_after = Pt(10)

for p in d.paragraphs:
    if p.style.name == 'Source Code':
        for r in p.runs:
            r.font.size = Pt(7.5); r.font.name = 'Consolas'
    if p.style.name in ('Captioned Figure', 'Figure', 'Image Caption') or p._p.xpath('.//pic:pic'):
        p.alignment = 1

for t in d.tables:
    tblPr = t._tbl.tblPr
    borders = OxmlElement('w:tblBorders')
    for edge in ('top', 'left', 'bottom', 'right', 'insideH', 'insideV'):
        e = OxmlElement(f'w:{edge}'); e.set(qn('w:val'), 'single'); e.set(qn('w:sz'), '4')
        e.set(qn('w:color'), 'B7C4D6'); borders.append(e)
    tblPr.append(borders)
    for i, row in enumerate(t.rows):
        for cell in row.cells:
            for p in cell.paragraphs:
                p.paragraph_format.space_after = Pt(1)
                for r in p.runs:
                    r.font.size = Pt(9)
                    if i == 0: r.font.bold = True
            if i == 0:
                tcPr = cell._tc.get_or_add_tcPr()
                shd = OxmlElement('w:shd'); shd.set(qn('w:val'), 'clear'); shd.set(qn('w:fill'), 'E3ECF8')
                tcPr.append(shd)

uf = OxmlElement('w:updateFields'); uf.set(qn('w:val'), 'true')
d.settings.element.append(uf)            # Word refreshes the table of contents on opening
docx = OUT + 'Lectures_MonteCarlo_Deterministic_Methods.docx'
d.save(docx)
print('written', docx)
