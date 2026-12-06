from __future__ import annotations

import math
import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
WIDTH_IN = 6.8

def element(tag, **attributes):
    node = OxmlElement("w:" + tag)
    for key, val in attributes.items():
        node.set(qn("w:" + key), str(val))
    return node

def drop(parent, *keys):
    for tag in keys:
        for child in parent.findall(qn("w:" + tag)):
            parent.remove(child)

def add_border(container, side, *, size=6):
    container.append(element(side, val="single", sz=size, color="323B41", space=0))

def author_table(table, keep_together=False):
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    props = table._tbl.tblPr
    drop(props, "tblpPr", "tblInd", "tblBorders", "shd", "tblLook")
    total_width = props.find(qn("w:tblW"))
    if total_width is None:
        total_width = element("tblW")
        props.insert_element_before(total_width, "w:jc", "w:tblLayout")
    total_width.set(qn("w:type"), "dxa")
    total_width.set(qn("w:w"), str(round(WIDTH_IN * 1440)))
    borders = element("tblBorders")
    add_border(borders, "top", size=7)
    add_border(borders, "bottom", size=7)
    for side in ("left","right","insideH","insideV"):
        borders.append(element(side, val="nil"))
    props.insert_element_before(borders, "w:shd", "w:tblLayout", "w:tblCellMar", "w:tblLook")
    margin = element("tblCellMar")
    for side, value in (("top",44),("bottom",44),("left",67),("right",67)):
        margin.append(element(side, w=value, type="dxa"))
    drop(props,"tblCellMar")
    props.append(margin)
    cols = len(table.columns)
    weights = []
    for j in range(cols):
        texts = [row.cells[j].text or "".join(row.cells[j]._tc.xpath(".//m:t/text()"))
                 for row in table.rows]
        longest = max([len(text) for text in texts] + [1])
        weights.append(1.0 + min(math.log2(1+longest/12),3.2) + (0.32 if j == 0 else 0))
    width_twips = round(WIDTH_IN * 1440)
    widths = [round(width_twips * weight / sum(weights)) for weight in weights]
    widths[-1] += width_twips - sum(widths)
    from docx.shared import Twips
    for column, width in zip(table.columns, widths):
        column.width = Twips(width)
    for ri, row in enumerate(table.rows):
        rp = row._tr.get_or_add_trPr()
        rp.append(element("cantSplit"))
        if ri == 0:
            drop(rp,"tblHeader")
            rp.append(element("tblHeader",val="true"))
        for j, cell in enumerate(row.cells):
            cell.width = table.columns[j].width
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            cp = cell._tc.get_or_add_tcPr()
            drop(cp,"tcBorders","shd")
            if ri == 0:
                rules = element("tcBorders")
                add_border(rules,"bottom",size=5)
                cp.insert_element_before(rules, "w:shd", "w:tcMar", "w:textDirection", "w:vAlign")
            for p in cell.paragraphs:
                p.paragraph_format.space_after = Pt(0)
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.line_spacing = 1.04
                p.paragraph_format.keep_with_next = ri == 0 or ((keep_together or len(table.rows) <= 6) and ri < len(table.rows)-1)
                p.paragraph_format.widow_control = False
                if ri == 0 or j == 0:
                    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
                for run in p.runs:
                    run.font.name = "Calibri"
                    run.font.size = Pt(8.8 if cols < 8 else 8.15)
                    if ri == 0:
                        run.bold = True

def finalize(path, stem):
    si = stem.startswith("Supplementary")
    cover_letter = stem.startswith("Cover_Letter")
    doc = Document(path)
    for section in doc.sections:
        section.page_width = Inches(8.5)
        section.page_height = Inches(11)
        section.left_margin = Inches(.85)
        section.right_margin = Inches(.85)
        section.top_margin = Inches(.76)
        section.bottom_margin = Inches(.74)
        footer = section.footer.paragraphs[0]
        footer.clear()
        footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = footer.add_run()
        run.font.size = Pt(9)
        field = element("fldSimple", instr="PAGE")
        run._element.addnext(field)
    if stem.startswith("Manuscript"):
        # Pandoc caps images at the reference template width before final margins.
        for shape in doc.inline_shapes:
            target_width = Inches(WIDTH_IN)
            aspect_ratio = shape.height / shape.width
            shape.width = target_width
            shape.height = int(round(target_width * aspect_ratio))
    for name in ["Normal", "Body Text", "First Paragraph", "Compact", "Caption"]:
        if name not in doc.styles:
            continue
        style = doc.styles[name]
        style.font.name = "Calibri"
        style.font.size = Pt(10.5 if name != "Caption" else 9.2)
        style.font.color.rgb = RGBColor.from_string("212B34")
        if name == "Caption":
            style.font.bold = False
        style.paragraph_format.space_after = Pt(6)
        style.paragraph_format.line_spacing = 1.12
    for name in ["Title","Heading 1","Heading 2","Heading 3"]:
        style = doc.styles[name]
        style.font.name = "Calibri"
        style.font.color.rgb = RGBColor.from_string("21323D")
        style.font.size = Pt({"Title":20,"Heading 1":15,"Heading 2":12.5,"Heading 3":11}[name])
        style.font.bold = True
        pf = style.paragraph_format
        pf.keep_with_next = True
        pf.space_before = Pt(10 if name != "Title" else 0)
        pf.space_after = Pt(5)
        style_p = style.element.find(qn("w:pPr"))
        if style_p is not None:
            drop(style_p,"pBdr")
    references = False
    for p in doc.paragraphs:
        if p.style.name == "Heading 1":
            references = p.text == "References"
        if p._p.xpath(".//w:drawing"):
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.space_before = Pt(5)
            p.paragraph_format.space_after = Pt(2)
        elif re.match(r"^Figure [1-7]\.", p.text):
            p.style = "Caption"
            p.paragraph_format.space_after = Pt(10)
            p.paragraph_format.keep_together = True
        elif re.match(r"^(?:Table|Box) 1\.", p.text):
            p.style = "Caption"
            p.paragraph_format.keep_with_next = True
        elif references and p.text != "References" and p.text.strip():
            p.paragraph_format.left_indent = Inches(.26)
            p.paragraph_format.first_line_indent = Inches(-.26)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.02
            for span in p.runs:
                span.font.size = Pt(9.65)
        if si and p.style.name.startswith("Heading"):
            p.paragraph_format.keep_with_next = True
        if si and p._p.xpath("./w:pPr/w:pBdr") and not p.text.strip():
            p._p.getparent().remove(p._p)
    for t in doc.tables:
        author_table(t,keep_together=stem.startswith('Manuscript'))
    if cover_letter:
        for section in doc.sections:
            section.footer.paragraphs[0].clear()
        for paragraph in doc.paragraphs:
            paragraph.paragraph_format.space_after = Pt(10)
    if si:
        doc.core_properties.title = "Supplementary Information"
    elif cover_letter:
        doc.core_properties.title = "Cover letter to Nature Communications"
    else:
        doc.core_properties.title = doc.paragraphs[0].text
    doc.core_properties.author = "Ningkun Xiao, Irina A. Tuzankina, Mikhail A. Bolkov, Valery A. Chereshnev, Guojun Liu"
    doc.core_properties.subject = "Statistical genetics research article"
    rel_namespace = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
    referenced = {value for item in doc.part.element.iter() for attr, value in item.attrib.items()
                  if attr.startswith(rel_namespace)}
    stale_image_ids = [key for key, rel in doc.part.rels.items()
                       if rel.reltype.endswith("/image") and key not in referenced]
    for key in stale_image_ids:
        del doc.part.rels[key]
    doc.save(path)

def build(pandoc, reference):
    for stem in ("Manuscript_V4_Route_B_EN", "Supplementary_Information_V4_Route_B_EN",
                 "Cover_Letter_Nature_Communications_EN"):
        dest = ROOT / f"{stem}.docx"
        subprocess.run([pandoc, f"{stem}.md", "-f", "markdown-implicit_figures",
                        "--reference-doc", reference, "-o", str(dest)], cwd=ROOT, check=True)
        finalize(dest,stem)

if __name__ == "__main__":
    pandoc=sys.argv[1]
    if len(sys.argv)>2:
        build(pandoc,sys.argv[2])
    else:
        with TemporaryDirectory(prefix="v4-papers-") as temporary:
            reference=Path(temporary)/"reference.docx"
            reference.write_bytes(subprocess.check_output([pandoc,"--print-default-data-file=reference.docx"]))
            build(pandoc,str(reference))



