#!/usr/bin/env python3
"""Convert ALST_MANUSCRIPT_COMPILED.md to a formatted Word document."""

from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
import re
import os


def add_formatted_paragraph(doc, text, style='Normal', bold=False, italic=False,
                            font_size=None, alignment=None, space_after=None):
    p = doc.add_paragraph(style=style)
    if alignment:
        p.alignment = alignment

    parts = re.split(r'(\*\*.*?\*\*|\*[^*]+\*)', text)
    for part in parts:
        if part.startswith('**') and part.endswith('**'):
            run = p.add_run(part[2:-2])
            run.bold = True
        elif part.startswith('*') and part.endswith('*') and not part.startswith('**'):
            run = p.add_run(part[1:-1])
            run.italic = True
        else:
            run = p.add_run(part)
            run.bold = bold
            run.italic = italic

        if font_size:
            run.font.size = Pt(font_size)

    if space_after is not None:
        p.paragraph_format.space_after = Pt(space_after)
    return p


def parse_table(lines):
    rows = []
    for line in lines:
        line = line.strip()
        if line.startswith('|') and line.endswith('|'):
            cells = [c.strip() for c in line.split('|')[1:-1]]
            if all(set(c) <= set('- :') for c in cells):
                continue
            rows.append(cells)
    if not rows:
        return None, None
    return rows[0], rows[1:]


def add_table_to_doc(doc, header, rows):
    num_cols = len(header)
    table = doc.add_table(rows=1 + len(rows), cols=num_cols, style='Light Grid Accent 1')
    table.alignment = WD_TABLE_ALIGNMENT.CENTER

    for i, h in enumerate(header):
        cell = table.rows[0].cells[i]
        cell.text = ''
        p = cell.paragraphs[0]
        run = p.add_run(re.sub(r'\*\*(.*?)\*\*', r'\1', h))
        run.bold = True
        run.font.size = Pt(9)

    for r_idx, row in enumerate(rows):
        for c_idx, cell_text in enumerate(row):
            if c_idx < num_cols:
                cell = table.rows[r_idx + 1].cells[c_idx]
                cell.text = ''
                p = cell.paragraphs[0]
                parts = re.split(r'(\*\*.*?\*\*)', cell_text)
                for part in parts:
                    if part.startswith('**') and part.endswith('**'):
                        run = p.add_run(part[2:-2])
                        run.bold = True
                    else:
                        run = p.add_run(part)
                    run.font.size = Pt(9)


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    md_path = os.path.join(script_dir, 'ALST_MANUSCRIPT_COMPILED.md')

    with open(md_path, 'r') as f:
        content = f.read()

    doc = Document()

    style = doc.styles['Normal']
    font = style.font
    font.name = 'Times New Roman'
    font.size = Pt(11)

    for heading_level in range(1, 5):
        hs = doc.styles[f'Heading {heading_level}']
        hs.font.name = 'Times New Roman'
        hs.font.color.rgb = RGBColor(0, 0, 0)

    sections = doc.sections
    for section in sections:
        section.top_margin = Inches(1)
        section.bottom_margin = Inches(1)
        section.left_margin = Inches(1)
        section.right_margin = Inches(1)

    lines = content.split('\n')
    i = 0
    table_lines = []

    while i < len(lines):
        line = lines[i]
        stripped = line.strip()

        if stripped.startswith('---'):
            i += 1
            continue

        if stripped.startswith('|') and stripped.endswith('|'):
            table_lines.append(stripped)
            i += 1
            while i < len(lines) and lines[i].strip().startswith('|') and lines[i].strip().endswith('|'):
                table_lines.append(lines[i].strip())
                i += 1
            header, rows = parse_table(table_lines)
            if header and rows:
                add_table_to_doc(doc, header, rows)
                doc.add_paragraph()
            table_lines = []
            continue

        if stripped.startswith('# ') and not stripped.startswith('## '):
            text = stripped[2:]
            text_clean = re.sub(r'\*\*(.*?)\*\*', r'\1', text)
            text_clean = re.sub(r'\*(.*?)\*', r'\1', text_clean)
            doc.add_heading(text_clean, level=1)
            i += 1
            continue

        if stripped.startswith('## '):
            text = stripped[3:]
            text_clean = re.sub(r'\*\*(.*?)\*\*', r'\1', text)
            text_clean = re.sub(r'\*(.*?)\*', r'\1', text_clean)
            doc.add_heading(text_clean, level=2)
            i += 1
            continue

        if stripped.startswith('### '):
            text = stripped[4:]
            text_clean = re.sub(r'\*\*(.*?)\*\*', r'\1', text)
            text_clean = re.sub(r'\*(.*?)\*', r'\1', text_clean)
            doc.add_heading(text_clean, level=3)
            i += 1
            continue

        if stripped.startswith('#### '):
            text = stripped[5:]
            text_clean = re.sub(r'\*\*(.*?)\*\*', r'\1', text)
            doc.add_heading(text_clean, level=4)
            i += 1
            continue

        if stripped == '':
            i += 1
            continue

        if stripped.startswith('- '):
            text = stripped[2:]
            add_formatted_paragraph(doc, text, style='List Bullet')
            i += 1
            continue

        if re.match(r'^\d+\.\s', stripped):
            text = re.sub(r'^\d+\.\s*', '', stripped)
            add_formatted_paragraph(doc, text, style='List Number')
            i += 1
            continue

        if stripped.startswith('[') and stripped.endswith(']'):
            p = doc.add_paragraph()
            run = p.add_run(stripped)
            run.italic = True
            run.font.color.rgb = RGBColor(128, 0, 0)
            run.font.size = Pt(10)
            i += 1
            continue

        add_formatted_paragraph(doc, stripped)
        i += 1

    output_path = os.path.join(script_dir, 'ALST_MANUSCRIPT_COMPILED.docx')
    doc.save(output_path)
    print(f"Saved: {output_path}")


if __name__ == '__main__':
    main()
