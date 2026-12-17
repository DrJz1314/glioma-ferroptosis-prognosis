from docx import Document
from copy import deepcopy
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

def first_formatted_run(p):
    for r in p.runs:
        if r.font.name and r.font.size and len(r.text.strip())>0:
            return r
    return None

def fix_doc(fn):
    d = Document(fn)
    for i,p in enumerate(d.paragraphs):
        txt = p.text
        if not txt.strip():
            continue
        # copy from previous body paragraph for brand new body paragraph
        if txt.startswith('Proliferation is a major determinant'):
            prev = d.paragraphs[i-1]
            p.paragraph_format.alignment = prev.paragraph_format.alignment
            p.paragraph_format.first_line_indent = prev.paragraph_format.first_line_indent
            p.paragraph_format.line_spacing = prev.paragraph_format.line_spacing
            p.paragraph_format.space_after = prev.paragraph_format.space_after
            p.paragraph_format.space_before = prev.paragraph_format.space_before
        # determine target run template from first formatted run in para or adjacent body
        tmpl = first_formatted_run(p)
        if tmpl is None:
            # search nearby body paragraphs
            for j in range(max(0,i-3), min(len(d.paragraphs), i+4)):
                if d.paragraphs[j].text.strip() and first_formatted_run(d.paragraphs[j]):
                    # avoid headings: choose nearest with font <= 12 and not bold
                    r = first_formatted_run(d.paragraphs[j])
                    if r.font.size and r.font.size.pt <= 11.5 and not r.bold:
                        tmpl = r; break
        for r in p.runs:
            if r.font.name is None or r.font.size is None:
                if tmpl is not None:
                    r.font.name = tmpl.font.name
                    r.font.size = tmpl.font.size
                    r.bold = tmpl.bold
                    r.italic = tmpl.italic
                else:
                    r.font.name = 'Times New Roman'
                    r.font.size = Pt(11)
                    r.bold = False
    d.save(fn)
    print('saved', fn)

for fn in ['论文完整投稿稿.docx','论文Methods与Results草稿.docx','论文Introduction与Discussion草稿.docx']:
    fix_doc(fn)
