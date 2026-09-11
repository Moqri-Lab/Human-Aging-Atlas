#!/usr/bin/env python3
"""Build the public-repository handoff DOCX from its canonical Markdown file."""

from __future__ import annotations

import argparse
import subprocess
import tempfile
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_ROW_HEIGHT_RULE
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = ROOT / "docs" / "Human Aging Atlas Complete Project Handoff and Continuation Prompt.md"
DEFAULT_OUTPUT = ROOT / "docs" / "Human Aging Atlas Complete Project Handoff and Continuation Prompt.docx"

BLACK = "000000"
WHITE = "FFFFFF"
TABLE_BORDER = "777777"


def set_cell_shading(cell, fill: str = WHITE) -> None:
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = tc_pr.find(qn("w:shd"))
    if shd is None:
        shd = OxmlElement("w:shd")
        tc_pr.append(shd)
    shd.set(qn("w:fill"), fill)


def set_cell_margins(cell, top=70, start=90, bottom=70, end=90) -> None:
    tc = cell._tc
    tc_pr = tc.get_or_add_tcPr()
    tc_mar = tc_pr.first_child_found_in("w:tcMar")
    if tc_mar is None:
        tc_mar = OxmlElement("w:tcMar")
        tc_pr.append(tc_mar)
    for margin, value in (("top", top), ("start", start), ("bottom", bottom), ("end", end)):
        node = tc_mar.find(qn(f"w:{margin}"))
        if node is None:
            node = OxmlElement(f"w:{margin}")
            tc_mar.append(node)
        node.set(qn("w:w"), str(value))
        node.set(qn("w:type"), "dxa")


def set_table_borders(table) -> None:
    tbl_pr = table._tbl.tblPr
    borders = tbl_pr.first_child_found_in("w:tblBorders")
    if borders is None:
        borders = OxmlElement("w:tblBorders")
        tbl_pr.append(borders)
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        element = borders.find(qn(f"w:{edge}"))
        if element is None:
            element = OxmlElement(f"w:{edge}")
            borders.append(element)
        element.set(qn("w:val"), "single")
        element.set(qn("w:sz"), "4")
        element.set(qn("w:space"), "0")
        element.set(qn("w:color"), TABLE_BORDER)


def repeat_table_header(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    tr_pr.append(tbl_header)


def keep_with_next(paragraph) -> None:
    p_pr = paragraph._p.get_or_add_pPr()
    keep_next = p_pr.find(qn("w:keepNext"))
    if keep_next is None:
        keep_next = OxmlElement("w:keepNext")
        p_pr.append(keep_next)


def prevent_row_split(row) -> None:
    tr_pr = row._tr.get_or_add_trPr()
    cant_split = OxmlElement("w:cantSplit")
    tr_pr.append(cant_split)


def add_page_number(paragraph) -> None:
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar")
    begin.set(qn("w:fldCharType"), "begin")
    instruction = OxmlElement("w:instrText")
    instruction.set(qn("xml:space"), "preserve")
    instruction.text = " PAGE "
    separate = OxmlElement("w:fldChar")
    separate.set(qn("w:fldCharType"), "separate")
    end = OxmlElement("w:fldChar")
    end.set(qn("w:fldCharType"), "end")
    run._r.extend((begin, instruction, separate, end))


def set_all_text_black(document: Document) -> None:
    for paragraph in document.paragraphs:
        for run in paragraph.runs:
            run.font.color.rgb = RGBColor(0, 0, 0)
    for table in document.tables:
        for row in table.rows:
            for cell in row.cells:
                for paragraph in cell.paragraphs:
                    for run in paragraph.runs:
                        run.font.color.rgb = RGBColor(0, 0, 0)


def configure_styles(document: Document) -> None:
    styles = document.styles

    normal = styles["Normal"]
    normal.font.name = "Aptos"
    normal.font.size = Pt(9.5)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    normal.paragraph_format.space_after = Pt(4)
    normal.paragraph_format.line_spacing = 1.06

    heading_settings = {
        "Title": (20, 10),
        "Heading 1": (15, 8),
        "Heading 2": (12.5, 6),
        "Heading 3": (10.5, 4),
        "Heading 4": (9.5, 3),
    }
    for name, (size, after) in heading_settings.items():
        if name not in styles:
            continue
        style = styles[name]
        style.font.name = "Aptos Display" if name in {"Title", "Heading 1"} else "Aptos"
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.paragraph_format.space_before = Pt(10 if name != "Title" else 0)
        style.paragraph_format.space_after = Pt(after)
        style.paragraph_format.keep_with_next = True

    for name in ("Compact", "Block Text", "Body Text", "First Paragraph"):
        if name in styles:
            styles[name].font.name = "Aptos"
            styles[name].font.size = Pt(9.5)
            styles[name].font.color.rgb = RGBColor(0, 0, 0)

    if "Source Code" in styles:
        styles["Source Code"].font.name = "Courier New"
        styles["Source Code"].font.size = Pt(8)
        styles["Source Code"].font.color.rgb = RGBColor(0, 0, 0)
        styles["Source Code"].paragraph_format.space_after = Pt(3)

    if "Hyperlink" in styles:
        styles["Hyperlink"].font.color.rgb = RGBColor(0, 0, 0)
        styles["Hyperlink"].font.underline = True

    for name in ("TOC Heading", "Contents Heading"):
        if name in styles:
            styles[name].font.name = "Aptos Display"
            styles[name].font.size = Pt(15)
            styles[name].font.bold = True
            styles[name].font.color.rgb = RGBColor(0, 0, 0)

    for name in [style.name for style in styles if style.name.startswith("TOC ")]:
        style = styles[name]
        style.font.name = "Aptos"
        style.font.size = Pt(8.5)
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.paragraph_format.space_after = Pt(1)


def configure_sections(document: Document) -> None:
    for section in document.sections:
        section.page_width = Inches(8.5)
        section.page_height = Inches(11)
        section.top_margin = Inches(0.55)
        section.bottom_margin = Inches(0.55)
        section.left_margin = Inches(0.6)
        section.right_margin = Inches(0.6)
        section.header_distance = Inches(0.25)
        section.footer_distance = Inches(0.25)
        section.start_type = WD_SECTION.NEW_PAGE

        footer = section.footer
        paragraph = footer.paragraphs[0]
        add_page_number(paragraph)
        for run in paragraph.runs:
            run.font.name = "Aptos"
            run.font.size = Pt(8)
            run.font.color.rgb = RGBColor(0, 0, 0)


def configure_paragraphs(document: Document) -> None:
    for paragraph in document.paragraphs:
        style_name = paragraph.style.name if paragraph.style else ""
        if style_name.startswith("Heading") or style_name in {"Title", "TOC Heading", "Contents Heading"}:
            keep_with_next(paragraph)
        if style_name == "Block Text":
            paragraph.paragraph_format.left_indent = Inches(0.2)
            paragraph.paragraph_format.right_indent = Inches(0.1)
            paragraph.paragraph_format.space_before = Pt(4)
            paragraph.paragraph_format.space_after = Pt(6)
        if style_name == "Source Code":
            paragraph.paragraph_format.left_indent = Inches(0.18)
            paragraph.paragraph_format.right_indent = Inches(0.08)


def configure_tables(document: Document) -> None:
    for table in document.tables:
        table.autofit = True
        set_table_borders(table)
        if table.rows:
            repeat_table_header(table.rows[0])
        for row_index, row in enumerate(table.rows):
            prevent_row_split(row)
            row.height_rule = WD_ROW_HEIGHT_RULE.AUTO
            for cell in row.cells:
                cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                set_cell_shading(cell, WHITE)
                set_cell_margins(cell)
                for paragraph in cell.paragraphs:
                    paragraph.paragraph_format.space_before = Pt(0)
                    paragraph.paragraph_format.space_after = Pt(1.5)
                    paragraph.paragraph_format.line_spacing = 1.0
                    for run in paragraph.runs:
                        run.font.name = "Aptos"
                        run.font.size = Pt(8)
                        run.font.color.rgb = RGBColor(0, 0, 0)
                        if row_index == 0:
                            run.font.bold = True


def build_docx(source: Path, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="haa-handoff-") as temp_dir:
        intermediate = Path(temp_dir) / "handoff.docx"
        subprocess.run(
            [
                "pandoc",
                str(source),
                "--from=gfm",
                "--to=docx",
                "--output",
                str(intermediate),
            ],
            check=True,
        )

        document = Document(intermediate)
        configure_styles(document)
        configure_sections(document)
        configure_paragraphs(document)
        configure_tables(document)
        set_all_text_black(document)

        core = document.core_properties
        core.title = "Human Aging Atlas Complete Project Handoff and Continuation Prompt"
        core.subject = "Public-repository continuation specification for contributors and AI assistants"
        core.author = "Rey Zafarnejad, PhD, MS"
        core.keywords = "Human Aging Atlas, handoff, continuation prompt, validation, GitHub"
        document.save(output)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    build_docx(args.input.resolve(), args.output.resolve())
    print(args.output.resolve())


if __name__ == "__main__":
    main()
