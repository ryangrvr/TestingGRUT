"""Export the archived Markdown through Pandoc, Word XML and LibreOffice."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Pt, RGBColor


def format_book(path):
    book = Document(path)
    footer = book.sections[0].footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    field = footer.add_run()
    field.font.size = Pt(9)
    field.font.color.rgb = RGBColor.from_string("546464")
    page = OxmlElement("w:fldSimple")
    page.set(qn("w:instr"), "PAGE")
    field._r.addnext(page)

    for paragraph in book.paragraphs:
        if paragraph.style.name == "Heading 1" and (
            paragraph.text.startswith(("Part II.", "Part III.", "Part IV.", "Part V."))
            or paragraph.text == "Appendices"
        ):
            paragraph.paragraph_format.page_break_before = True
    for table in book.tables:
        if ([cell.text for cell in table.rows[0].cells] == ["ID", "Input and use", "Scope or dependency"]):
            available = sum(column.width for column in table.columns)
            widths = [round(available * fraction) for fraction in (.085, .435, .480)]
            table.autofit = False
            for column, width in zip(table.columns, widths):
                column.width = width
                for cell in column.cells:
                    cell.width = width
        for row in table.rows:
            properties = row._tr.get_or_add_trPr()
            if properties.find(qn("w:cantSplit")) is None:
                properties.append(OxmlElement("w:cantSplit"))
    book.save(path)


def render(source, destination, soffice):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="grut-pdf-") as temporary:
        stage = Path(temporary)
        manuscript = stage / "GRUT_WORKING_THEORY.docx"
        subprocess.run(["pandoc", str(source), "--from=markdown+gfm_auto_identifiers",
                        "--standalone", "--to=docx", "-o", str(manuscript)], check=True)
        format_book(manuscript)
        flags = {"UseTaggedPDF": {"type": "boolean", "value": "true"},
                 "ExportBookmarks": {"type": "boolean", "value": "true"}}
        subprocess.run([soffice, f"-env:UserInstallation={(stage / 'lo-profile').as_uri()}",
                        "--headless", "--convert-to", f"pdf:writer_pdf_Export:{json.dumps(flags)}",
                        "--outdir", str(stage), str(manuscript)], check=True)
        shutil.copyfile(manuscript.with_suffix(".pdf"), destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--soffice", default="soffice")
    args = parser.parse_args()
    render(args.source.resolve(strict=True), args.output.resolve(), args.soffice)
