"""Place panel files on one page at the coordinates of a layout table.

The layout gives, in mm from the top left of the page, where the drawn content
of each panel starts and where its letter goes. Each panel is cropped to its
drawn content first, so the coordinates do not depend on the white margin of
the panel file. Writes <out>.pdf, <out>.svg, <out>.png and <out>_placed.tsv.
"""
import argparse
import csv
import re
import subprocess
import tempfile
from pathlib import Path

from PIL import Image, ImageOps

RENDER_DPI = 600
MM_PER_PT = 25.4 / 72
LETTER_PT = 8
# Kept around the drawn content of each panel.
MARGIN_PT = 0.5


def pdf_size_pt(pdf_path):
    info = subprocess.run(["pdfinfo", str(pdf_path)], check=True, capture_output=True, text=True).stdout
    width, height = re.search(r"Page size:\s+([\d.]+) x ([\d.]+) pts", info).groups()
    return float(width), float(height)


def drawn_box_pt(pdf_path, width_pt):
    with tempfile.TemporaryDirectory() as tmp:
        # Ghostscript draws the standard Helvetica the panels name at its own
        # widths, as pdflatex embeds it; poppler substitutes a narrower font.
        subprocess.run(["gs", "-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pnggray", f"-r{RENDER_DPI}",
                        f"-sOutputFile={tmp}/page.png", str(pdf_path)], check=True)
        page = Image.open(f"{tmp}/page.png").convert("L")
        page.load()
    pt_per_px = width_pt / page.width
    x0, y0, x1, y1 = [edge * pt_per_px for edge in ImageOps.invert(page).getbbox()]
    return [x0 - MARGIN_PT, y0 - MARGIN_PT, x1 + MARGIN_PT, y1 + MARGIN_PT]


def read_panel(panel_dir, name):
    svg = (panel_dir / f"{name}.svg").read_text()
    root = re.search(r"<svg [^>]*>", svg).group(0)
    body = svg[svg.index(root) + len(root):svg.rindex("</svg>")]
    # The PDF device rounds the page down to whole points, so the box is
    # measured on the PDF's own size, not the SVG's.
    width_pt, height_pt = pdf_size_pt(panel_dir / f"{name}.pdf")
    return {"name": name, "body": body, "height_pt": height_pt,
            "box": drawn_box_pt(panel_dir / f"{name}.pdf", width_pt)}


def crop_pdf(panel, panel_dir, out_dir):
    x0, y0, x1, y1 = panel["box"]
    box = f"{x0:.2f} {panel['height_pt'] - y1:.2f} {x1:.2f} {panel['height_pt'] - y0:.2f}"
    cropped = out_dir / f"{panel['name']}.pdf"
    subprocess.run(["pdfcrop", "--bbox", box, str(panel_dir / f"{panel['name']}.pdf"), str(cropped)],
                   check=True, capture_output=True)
    return cropped


def write_pdf(rows, panels, page_mm, panel_dir, out_path):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        nodes = []
        for row in rows:
            cropped = crop_pdf(panels[row["panel"]], panel_dir, tmp)
            nodes.append(f"\\node[anchor=north west,inner sep=0] at ({row['x_mm']}mm,-{row['y_mm']}mm) "
                         f"{{\\includegraphics{{{cropped.name}}}}};")
            if row["letter"]:
                nodes.append(f"\\node[anchor=north west,inner sep=0] at ({row['letter_x_mm']}mm,"
                             f"-{row['letter_y_mm']}mm) {{\\fontsize{{{LETTER_PT}}}{{{LETTER_PT}}}"
                             f"\\selectfont\\bfseries {row['letter']}}};")
        tex = "\n".join([
            "\\documentclass{article}",
            f"\\usepackage[paperwidth={page_mm[0]}mm,paperheight={page_mm[1]}mm,margin=0mm]{{geometry}}",
            "\\usepackage{graphicx,tikz,helvet}",
            "\\renewcommand{\\familydefault}{\\sfdefault}",
            "\\pagestyle{empty}\\setlength{\\parindent}{0pt}",
            "\\begin{document}",
            "\\begin{tikzpicture}[remember picture,overlay,shift={(current page.north west)}]",
            *nodes,
            "\\end{tikzpicture}",
            "\\end{document}"])
        (tmp / "page.tex").write_text(tex)
        for _ in range(2):
            subprocess.run(["pdflatex", "-interaction=nonstopmode", "page.tex"], cwd=tmp, check=True,
                           capture_output=True)
        out_path.write_bytes((tmp / "page.pdf").read_bytes())


def write_svg(rows, panels, page_mm, out_path):
    page_pt = [side / MM_PER_PT for side in page_mm]
    parts = [f"<svg xmlns='http://www.w3.org/2000/svg' xmlns:xlink='http://www.w3.org/1999/xlink' "
             f"width='{page_mm[0]}mm' height='{page_mm[1]}mm' viewBox='0 0 {page_pt[0]:.2f} {page_pt[1]:.2f}'>",
             "<rect width='100%' height='100%' fill='#FFFFFF'/>"]
    for row in rows:
        x0, y0, x1, y1 = panels[row["panel"]]["box"]
        parts.append(f"<svg id='{row['panel']}' x='{float(row['x_mm']) / MM_PER_PT:.2f}' "
                     f"y='{float(row['y_mm']) / MM_PER_PT:.2f}' width='{x1 - x0:.2f}' height='{y1 - y0:.2f}' "
                     f"viewBox='{x0:.2f} {y0:.2f} {x1 - x0:.2f} {y1 - y0:.2f}'>"
                     f"{panels[row['panel']]['body']}</svg>")
        if row["letter"]:
            parts.append(f"<text x='{float(row['letter_x_mm']) / MM_PER_PT:.2f}' "
                         f"y='{float(row['letter_y_mm']) / MM_PER_PT + LETTER_PT * 0.75:.2f}' "
                         f"style='font-size: {LETTER_PT}px; font-weight: bold; "
                         f"font-family: Helvetica, Arial, sans-serif;'>{row['letter']}</text>")
    parts.append("</svg>")
    out_path.write_text("\n".join(parts))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layout", required=True)
    parser.add_argument("--panels", required=True, type=Path)
    parser.add_argument("--page-mm", required=True, nargs=2, type=float)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    with open(args.layout) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    panels = {row["panel"]: read_panel(args.panels, row["panel"]) for row in rows}

    write_pdf(rows, panels, args.page_mm, args.panels, args.out.with_suffix(".pdf"))
    write_svg(rows, panels, args.page_mm, args.out.with_suffix(".svg"))
    subprocess.run(["pdftoppm", "-r", "300", "-png", "-singlefile", str(args.out.with_suffix(".pdf")),
                    str(args.out)], check=True)

    with open(f"{args.out}_placed.tsv", "w") as handle:
        handle.write("panel\tx_mm\ty_mm\twidth_mm\theight_mm\n")
        for row in rows:
            x0, y0, x1, y1 = panels[row["panel"]]["box"]
            handle.write(f"{row['panel']}\t{row['x_mm']}\t{row['y_mm']}\t{(x1 - x0) * MM_PER_PT:.1f}\t"
                         f"{(y1 - y0) * MM_PER_PT:.1f}\n")


if __name__ == "__main__":
    main()
