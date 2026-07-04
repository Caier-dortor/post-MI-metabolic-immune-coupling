"""
Export Manuscript_Consolidated.md to .docx for submission.
Also rebuilds Manuscript_Consolidated.md from source sections,
applying supplement reference insertions programmatically.

Usage:
  python export_manuscript.py              # rebuild .md from sources + export .docx
  python export_manuscript.py --docx-only    # export .docx from existing .md only
  python export_manuscript.py --aha          # rebuild AHA version (trimmed abstract + Novelty & Significance)
  python export_manuscript.py --cell-reports # rebuild for Cell Reports (original abstract, no N&S)
  python export_manuscript.py --bric          # rebuild for Basic Res Cardiol (trimmed 248-word abstract)
"""

import os
import re
from docx import Document
from docx.shared import Pt, Inches, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

ROOT = "D:/openclaw_workspace/figures_pub"
REF_DIR = os.path.join(ROOT, "output", "reference")
OUT_DIR = os.path.join(ROOT, "output", "submission")
os.makedirs(OUT_DIR, exist_ok=True)

# ── Source section files (in assembly order) ──────────────────────────
SECTION_FILES = [
    ("Abstract.md", "Abstract"),
    ("Introduction_Full_Draft.md", "Introduction"),
    ("Methods_Full_Draft.md", "Methods"),
    ("Results_Full_Draft.md", "Results"),
    ("Discussion_Full_Draft.md", "Discussion"),
    ("Conflict_of_Interest.md", "Conflict of Interest"),
    ("References.md", "References"),
]

TITLE = (
    "Macrophage metabolic-immune coupling after myocardial infarction "
    "reveals subtype-specific phagocytosis-MHC-II axis driving fibrosis"
)

RUNNING_TITLE = "Metabolic-immune coupling in MI"

AUTHORS = [
    ("Zhen-Guo Cai", "1,2", "#"),
    ("Lin-Lin Che", "3", "*"),
]

AFFILIATIONS = {
    "1": "Harbin Medical University, 157 Baojian Road, Nangang District, Harbin 150081, P.R. China",
    "2": "The Fourth Affiliated Hospital of Harbin Medical University, Harbin, Heilongjiang 150006, P.R. China",
    "3": "Heilongjiang University of Chinese Medicine, 24 Heping Street, Xiangfang District, Harbin, P.R. China",
}

CORRESPONDING_EMAIL = "chelinlin@hljucm.edu.cn; 840541@hrbmu.edu.cn"


# ── BRIC-specific section files ────────────────────────────────────
BRIC_SECTION_FILES = [
    ("Abstract_BRIC.md", "Abstract"),
    ("Introduction_Full_Draft.md", "Introduction"),
    ("Methods_Full_Draft.md", "Methods"),
    ("Results_Full_Draft.md", "Results"),
    ("Discussion_Full_Draft.md", "Discussion"),
    ("Conflict_of_Interest.md", "Conflict of Interest"),
    ("References.md", "References"),
]

# ── AHA-specific section files ──────────────────────────────────────
AHA_SECTION_FILES = [
    ("Abstract_AHA.md", "Abstract"),
    ("Introduction_Full_Draft.md", "Introduction"),
    ("Methods_Full_Draft.md", "Methods"),
    ("Results_Full_Draft.md", "Results"),
    ("Discussion_Full_Draft.md", "Discussion"),
    ("Novelty_Significance.md", "Novelty and Significance"),
    ("Conflict_of_Interest.md", "Conflict of Interest"),
    ("References.md", "References"),
]


def read_section(filename):
    path = os.path.join(REF_DIR, filename)
    with open(path, "r", encoding="utf-8") as f:
        return f.read()


def assemble_manuscript():
    """Assemble Manuscript_Consolidated.md from source sections."""
    return _assemble_from_sections(SECTION_FILES)


def assemble_manuscript_bric():
    """Assemble BRIC-formatted manuscript with trimmed 248-word abstract."""
    return _assemble_from_sections(BRIC_SECTION_FILES)


def assemble_manuscript_aha():
    """Assemble AHA-formatted manuscript with trimmed abstract and Novelty & Significance."""
    return _assemble_from_sections(AHA_SECTION_FILES)


def _assemble_from_sections(section_files):
    """Shared assembly: title + sections + supplement insertions."""
    lines = [f"# {TITLE}\n"]

    for filename, heading in section_files:
        content = read_section(filename)
        content = re.sub(r"^#\s+.*\n", "", content, count=1)
        content = content.strip()
        lines.append(f"# {heading}\n")
        lines.append(content)
        lines.append("")

    text = "\n".join(lines)

    # Supplement reference insertions (same for all formats)
    text = text.replace(
        "After quality control (Methods; Fig. 1A–D)",
        "After quality control (Methods; Fig. 1A–D; "
        "Supplementary Figs. S1, S2; Supplementary Table S1)",
    )
    text = text.replace(
        "and (vi) proliferating immune cells "
        "(*Top2a, Mki67, Cenpf, Birc5*).",
        "and (vi) proliferating immune cells "
        "(*Top2a, Mki67, Cenpf, Birc5*) (Supplementary Fig. S3).",
    )
    text = text.replace(
        "Immune composition analysis revealed profound "
        "condition-dependent remodelling (Fig. 3D–F).",
        "Immune composition analysis revealed profound "
        "condition-dependent remodelling (Fig. 3D–F; "
        "Supplementary Tables S13, S14).",
    )
    text = text.replace(
        "displayed the highest CM scores in IR and MI conditions (Fig. 5A)",
        "displayed the highest CM scores in IR and MI conditions "
        "(Fig. 5A; Supplementary Fig. S5; Supplementary Table S6)",
    )
    text = text.replace(
        "near-complete silencing in scar-associated macrophages (Fig. 5B).",
        "near-complete silencing in scar-associated macrophages "
        "(Fig. 5B; Supplementary Fig. S10; Supplementary Table S7).",
    )
    text = text.replace(
        "we observed **subtype-specific coupling patterns** (Fig. 5D).",
        "we observed **subtype-specific coupling patterns** "
        "(Fig. 5D; Supplementary Fig. S8; Supplementary Table S8).",
    )
    text = text.replace(
        "We performed pseudobulk differential expression analysis "
        "between IR and MI for each immune subtype "
        "(Fig. 4A–H; Supplementary Table S3).",
        "We performed pseudobulk differential expression analysis "
        "between IR and MI for each immune subtype "
        "(Fig. 4A–H; Supplementary Figs. S4, S6, S7; "
        "Supplementary Tables S3–S5).",
    )
    text = text.replace(
        "identified 12 motif-validated regulons across 9 unique TFs "
        "at NES ≥ 2.0 (Fig. S12; Supplementary Table S18).",
        "identified 12 motif-validated regulons across 9 unique TFs "
        "at NES ≥ 2.0 (Supplementary Fig. S13; "
        "Supplementary Tables S18, S19).",
    )
    text = text.replace(
        "followed distinct regulatory logic across subtypes (Fig. 5F).",
        "followed distinct regulatory logic across subtypes "
        "(Fig. 5F; Supplementary Figs. S7, S9; "
        "Supplementary Tables S9, S11).",
    )
    text = text.replace(
        "declining representation toward the core (Fig. 6A, C).",
        "declining representation toward the core "
        "(Fig. 6A, C; Supplementary Fig. S11; "
        "Supplementary Tables S15, S16).",
    )
    text = text.replace(
        "(Fig. 6D, top row; cf. Fig. 5F).",
        "(Fig. 6D, top row; cf. Fig. 5F; "
        "Supplementary Fig. S12; Supplementary Table S12).",
    )
    text = text.replace(
        "dominated by Spp1^hi inflammatory macrophages (Fig. 6E).",
        "dominated by Spp1^hi inflammatory macrophages "
        "(Fig. 6E; Supplementary Figs. S14–S17; "
        "Supplementary Tables S17, S20).",
    )
    text = text.replace(
        "was visualized by DotPlot across subtypes.\n",
        "was visualized by DotPlot across subtypes. "
        "Summary statistics for module scores, Hmox1 expression, "
        "phagocytic receptor expression, and iron metabolism genes "
        "are provided in Supplementary Tables S6–S11.\n",
    )
    text = text.replace(
        "including *Stat1*, *Irf8*, and *Nfkb1*.\n",
        "including *Stat1*, *Irf8*, and *Nfkb1*. "
        "Regulon definitions and per-cell AUCell activity scores "
        "are provided in Supplementary Tables S18 and S19.\n",
    )
    text = text.replace(
        "selected by maximum communication probability for visualization.\n",
        "selected by maximum communication probability for visualization. "
        "Full interaction results are provided in "
        "Supplementary Tables S17 and S20.\n",
    )
    text = text.replace(
        "bootstrap resampling (n = 1,000).\n",
        "bootstrap resampling (n = 1,000). "
        "SPOTlight deconvolution quality metrics (RMSE per spot) "
        "are shown in Supplementary Fig. S11; "
        "regional proportion summaries and per-sample statistics "
        "are provided in Supplementary Tables S15 and S16.\n",
    )

    return text


def md_to_docx(md_text, output_path):
    """Convert markdown manuscript to .docx with basic formatting."""
    doc = Document()

    # Page setup
    section = doc.sections[0]
    section.page_width = Cm(21.0)
    section.page_height = Cm(29.7)
    section.left_margin = Cm(2.54)
    section.right_margin = Cm(2.54)
    section.top_margin = Cm(2.54)
    section.bottom_margin = Cm(2.54)

    style = doc.styles["Normal"]
    font = style.font
    font.name = "Times New Roman"
    font.size = Pt(12)
    style.paragraph_format.line_spacing = 2.0
    style.paragraph_format.space_after = Pt(0)

    # ── Title page ──────────────────────────────────────────────────
    # Title
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run(TITLE)
    run.bold = True
    run.font.size = Pt(16)
    run.font.name = "Times New Roman"

    # Authors
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(24)
    author_strs = []
    for name, affs, mark in AUTHORS:
        author_strs.append(f"{name}{affs}{mark}")
    run = p.add_run(", ".join(author_strs))
    run.font.name = "Times New Roman"
    run.font.size = Pt(12)

    # Affiliations
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(12)
    for num in sorted(AFFILIATIONS.keys(), key=int):
        p2 = doc.add_paragraph()
        p2.alignment = WD_ALIGN_PARAGRAPH.CENTER
        run = p2.add_run(f"{num}. {AFFILIATIONS[num]}")
        run.font.name = "Times New Roman"
        run.font.size = Pt(10)

    # Co-first author note
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(6)
    run = p.add_run("# Co-first author")
    run.font.name = "Times New Roman"
    run.font.size = Pt(10)
    run.italic = True

    # Corresponding author
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run("* Corresponding author")
    run.font.name = "Times New Roman"
    run.font.size = Pt(10)
    run.italic = True

    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run(f"Email: {CORRESPONDING_EMAIL}")
    run.font.name = "Times New Roman"
    run.font.size = Pt(10)

    # Page break before main text
    doc.add_page_break()
    # ── End title page ──────────────────────────────────────────────

    lines = md_text.split("\n")
    i = 0
    first_title_skipped = False
    while i < len(lines):
        line = lines[i]

        # Empty line
        if not line.strip():
            i += 1
            continue

        # Section break (---)
        if line.strip() == "---":
            doc.add_page_break()
            i += 1
            continue

        # Title (# at start) — skip first occurrence (already on title page)
        if line.startswith("# "):
            if not first_title_skipped:
                first_title_skipped = True
                i += 1
                continue
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = p.add_run(line[2:].strip())
            run.bold = True
            run.font.size = Pt(18)
            run.font.name = "Times New Roman"
            i += 1
            continue

        # Section headings (## )
        if line.startswith("## "):
            p = doc.add_paragraph()
            run = p.add_run(line[3:].strip())
            run.bold = True
            run.font.size = Pt(14)
            run.font.name = "Times New Roman"
            i += 1
            continue

        # Bold markers (**text**)
        # Collect paragraph text
        para_lines = []
        while i < len(lines) and lines[i].strip() and not lines[i].startswith("#") and lines[i].strip() != "---":
            para_lines.append(lines[i])
            i += 1

        para_text = " ".join(para_lines)

        # Skip abstract structural labels
        if para_text.strip() in ("# Abstract",):
            continue

        p = doc.add_paragraph()
        # Parse inline bold and italic
        # Bold: **text**
        parts = re.split(r"(\*\*[^*]+\*\*)", para_text)
        for part in parts:
            if part.startswith("**") and part.endswith("**"):
                run = p.add_run(part[2:-2])
                run.bold = True
                run.font.name = "Times New Roman"
                run.font.size = Pt(12)
            elif part.startswith("*") and part.endswith("*") and len(part) > 2:
                inner = part[1:-1]
                run = p.add_run(inner)
                run.italic = True
                run.font.name = "Times New Roman"
                run.font.size = Pt(12)
            else:
                # Handle single * used for gene names
                # Simple approach: add as normal text
                run = p.add_run(part)
                run.font.name = "Times New Roman"
                run.font.size = Pt(12)

    doc.save(output_path)
    return output_path


# ── Main ──────────────────────────────────────────────────────────────
if __name__ == "__main__":
    import sys

    aha_mode = "--aha" in sys.argv
    cell_reports_mode = "--cell-reports" in sys.argv
    bric_mode = "--bric" in sys.argv
    docx_only = "--docx-only" in sys.argv

    if aha_mode:
        print("Assembling AHA manuscript (trimmed abstract + Novelty & Significance)...")
        md_text = assemble_manuscript_aha()
        out_name = "AHA_Manuscript.docx"
    elif cell_reports_mode:
        print("Assembling Cell Reports manuscript (original abstract, no N&S)...")
        md_text = assemble_manuscript()
        out_name = "CellReports_Manuscript.docx"
    elif bric_mode:
        print("Assembling Basic Res Cardiol manuscript (248-word abstract, no N&S)...")
        md_text = assemble_manuscript_bric()
        out_name = "BRIC_Manuscript.docx"
    elif not docx_only:
        print("Assembling manuscript from source sections...")
        md_text = assemble_manuscript()
        md_path = os.path.join(REF_DIR, "Manuscript_Consolidated.md")
        with open(md_path, "w", encoding="utf-8") as f:
            f.write(md_text)
        print(f"  -> {md_path}")
        out_name = "Manuscript.docx"
    else:
        md_path = os.path.join(REF_DIR, "Manuscript_Consolidated.md")
        with open(md_path, "r", encoding="utf-8") as f:
            md_text = f.read()
        print(f"Read existing: {md_path}")
        out_name = "Manuscript.docx"

    # Export .docx
    docx_path = os.path.join(OUT_DIR, out_name)
    md_to_docx(md_text, docx_path)
    print(f"  -> {docx_path}")

    print("\nExport complete.")
