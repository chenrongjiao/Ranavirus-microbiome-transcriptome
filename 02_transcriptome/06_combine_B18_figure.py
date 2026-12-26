
from pathlib import Path
import fitz
from PIL import Image

src = Path(
    "00_Revision_Audit/"
    "B18_Final_Sensitivity_20261221/Figures"
)

out = Path(
    "00_Revision_Audit/"
    "Supplementary_Table_S11_Final/Figures"
)

out.mkdir(parents=True, exist_ok=True)

panels = [
    (
        "A",
        "AS8ref_Pearson_heatmap.pdf"
    ),
    (
        "B",
        "AS8ref_Include_B18_PCA.pdf"
    ),
    (
        "C",
        "AS8ref_Exclude_B18_PCA.pdf"
    )
]

# ==========================================
# 1. Check original PDFs
# ==========================================

sources = []

for label, filename in panels:

    path = src / filename

    if not path.is_file():
        raise FileNotFoundError(path)

    doc = fitz.open(path)

    if len(doc) != 1:
        raise ValueError(
            f"{filename}: expected one page"
        )

    sources.append((label, doc))

    print(
        f"Loaded panel {label}: "
        f"{filename}; "
        f"size={doc[0].rect}"
    )

# ==========================================
# 2. Three-panel layout
# ==========================================

# Full-width journal figure:
# approximately 180 mm wide.

mm = 72 / 25.4

page_width = 180 * mm

margin = 3 * mm

gap = 2.5 * mm

panel_width = (
    page_width - 2 * margin - 2 * gap
) / 3

# Preserve original aspect ratios.

panel_heights = []

for label, doc in sources:

    rect = doc[0].rect

    h = panel_width * rect.height / rect.width

    panel_heights.append(h)

panel_height = max(panel_heights)

label_height = 15

page_height = (
    margin * 2
    + label_height
    + panel_height
)

combined = fitz.open()

page = combined.new_page(
    width=page_width,
    height=page_height
)

# ==========================================
# 3. Insert original vector graphics
# ==========================================

for i, (label, doc) in enumerate(sources):

    x0 = margin + i * (panel_width + gap)

    y0 = margin + label_height

    rect = fitz.Rect(
        x0,
        y0,
        x0 + panel_width,
        y0 + panel_height
    )

    page.show_pdf_page(
        rect,
        doc,
        0,
        keep_proportion=True
    )

    # Panel label

    page.insert_text(
        fitz.Point(x0 + 2, margin + 11),
        label,
        fontsize=11,
        fontname="hebo",
        color=(0, 0, 0)
    )

# ==========================================
# 4. Export vector PDF
# ==========================================

pdf_file = (
    out /
    "Supplementary_Figure_B18_Sensitivity.pdf"
)

combined.save(
    pdf_file,
    garbage=4,
    deflate=True
)

combined.close()

for label, doc in sources:
    doc.close()

# ==========================================
# 5. Export PNG and TIFF
# ==========================================

final_doc = fitz.open(pdf_file)

assert len(final_doc) == 1

page = final_doc[0]

# PNG: 300 dpi

png_file = (
    out /
    "Supplementary_Figure_B18_Sensitivity.png"
)

pix = page.get_pixmap(
    dpi=300,
    alpha=False
)

pix.save(png_file)

# TIFF: 600 dpi, LZW compression

tiff_file = (
    out /
    "Supplementary_Figure_B18_Sensitivity.tiff"
)

pix600 = page.get_pixmap(
    dpi=600,
    colorspace=fitz.csRGB,
    alpha=False
)

img = Image.frombytes(
    "RGB",
    (pix600.width, pix600.height),
    pix600.samples
)

img.save(
    tiff_file,
    compression="tiff_lzw",
    dpi=(600, 600)
)

final_doc.close()

# ==========================================
# 6. Verify output
# ==========================================

print("\n===== FINAL FIGURES =====")

for path in [pdf_file, png_file, tiff_file]:

    assert path.exists()
    assert path.stat().st_size > 0

    print(
        f"{path.name}: "
        f"{path.stat().st_size:,} bytes"
    )

with Image.open(tiff_file) as check:

    print("TIFF size:", check.size)
    print("TIFF resolution:", check.info.get("dpi"))

print("\nPASS: Three-panel figure exported")
print("B18_SUPPLEMENTARY_FIGURE_COMPLETE")

