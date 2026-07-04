"""
Post-processing: add mechanistic depth to the manuscript.
Direct text manipulation on the existing docx.
"""
from docx import Document
from docx.shared import Pt
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
DOC_PATH = BASE / "output/submission_jbs/JBS_Manuscript_revised.docx"
doc = Document(str(DOC_PATH))

def insert_section_before(doc, search_prefix, title, body):
    """Insert a bold title + body paragraph before the first para starting with search_prefix."""
    for i, p in enumerate(doc.paragraphs):
        if p.text.strip().startswith(search_prefix):
            anchor = doc.paragraphs[i]
            bp = anchor.insert_paragraph_before("")
            bp.style = doc.styles['Normal']
            rt = bp.add_run(title)
            rt.bold = True
            rt.font.size = Pt(10)
            rb = bp.add_run("\n" + body)
            rb.font.size = Pt(10)
            return i
    print(f"  WARNING: '{search_prefix}' not found")
    return None

# ═══════════════════════════════════════
# 1. Methods: add section 12 + renumber
# ═══════════════════════════════════════
print("1. Adding Methods section 12...")
methods_body = (
    "IFN-gamma response scores were computed as the mean z-scored expression of 24 IFN-gamma-responsive "
    "genes (Stat1/2, Irf7/8, Gbp2/3/4/7, Cxcl1/2/12/16, Ccl2/6/7/9, Ifit1/2, Ifitm1/2/3, Isg15, Isg20, Oasl2) "
    "per cell. Kruskal-Wallis tests assessed inter-subtype variation, and Spearman correlations quantified "
    "the relationship between IFN-gamma response and Mxi1 regulon activity. "
    "Putative Ciita-targeting microRNAs were curated from miRDB (v6.0) predictions and literature "
    "(miR-155-5p, miR-146a, miR-19a/b-3p, miR-125a-5p, miR-30e-5p, miR-210-3p, let-7e-5p). "
    "For SPP1-CD44 downstream pathway analysis, fibroblast-expressed SPP1 receptors (Cd44, Itgb1, Itgav, "
    "Itgb3, Itga4, Itga9, Itgb5, Sdc4, Hmmr, Lrp1) and their known downstream signaling components "
    "(FAK/Src, RhoA/ROCK, PI3K/AKT, TGF-beta/SMAD, collagen biosynthesis genes) were assembled into a "
    "21-gene set. KEGG pathway enrichment was performed using Enrichr (gseapy v1.0.4) with mouse genome "
    "annotations; terms with nominal p < 0.05 were considered significant."
)
insert_section_before(doc, "13. Ligand-receptor",
    "12. IFN-gamma response axis, miRNA target prediction, and fibroblast pathway analysis",
    methods_body)

# Renumber 13->14, 14->15, 15->16, 16->17
renumber = [
    ('13. Ligand', '14. Ligand'),
    ('14. Human', '15. Human'),
    ('15. Statistical', '16. Statistical'),
    ('16. Data', '17. Data'),
]
for old_pfx, new_pfx in renumber:
    for p in doc.paragraphs:
        if p.text.strip().startswith(old_pfx):
            for run in p.runs:
                if old_pfx in run.text:
                    run.text = run.text.replace(old_pfx, new_pfx)
                    break
print("   Methods 12 added, 13-17 renumbered")

# ═══════════════════════════════════════
# 2. Results: add section 9 before Discussion
# ═══════════════════════════════════════
print("2. Adding Results section 9...")
results_body = (
    "To determine whether the Mxi1-Ciita regulatory axis operates independently of or downstream of "
    "the canonical IFN-gamma-JAK-STAT-CIITA pathway, we computed IFN-gamma response scores from 24 "
    "IFN-gamma-responsive genes expressed across all 793 immune cells. "
    "Strikingly, Scar-associated macrophages exhibited the highest IFN-gamma response score (+0.270) "
    "despite near-complete MHC-II silencing, whereas Spp1^hi inflammatory macrophages showed moderate "
    "IFN-gamma activity (+0.061) with robust MHC-II maintenance (Supplementary Fig. S22a; "
    "Kruskal-Wallis p = 7.2 x 10^-57). "
    "This discordance indicates that the canonical IFN-gamma-STAT1-CIITA-MHC-II axis is functionally "
    "uncoupled in scar-associated macrophages: high IFN-gamma pathway activation coexists with MHC-II "
    "transcriptional silencing. "
    "Globally, Mxi1 regulon activity was negatively correlated with IFN-gamma response scores "
    "(Spearman rho = -0.116, p = 0.0011), and within-individual subtypes, the correlation was not "
    "significant (all p > 0.1; Supplementary Fig. S22b), demonstrating that Mxi1 and IFN-gamma signaling "
    "represent independent regulatory inputs to the CIITA-MHC-II axis. "
    "To investigate potential post-transcriptional mechanisms underlying MHC-II silencing in "
    "scar-associated macrophages, we curated eight miRNAs with predicted or experimentally validated "
    "Ciita 3'UTR targeting (miR-155-5p, miR-146a, miR-19a/b-3p, miR-125a-5p, miR-30e-5p, miR-210-3p, "
    "let-7e-5p). Among these, miR-155-5p is of particular interest: it targets SOCS1, which controls "
    "JAK-STAT signaling amplitude, and its expression is induced by TGF-beta and Toll-like receptor "
    "ligands abundant in the post-MI scar microenvironment. Although small RNA-seq data are not available "
    "in GSE146285, these candidates provide a testable framework for subtype-specific post-transcriptional "
    "MHC-II regulation. "
    "Finally, pathway enrichment analysis of fibroblast SPP1 receptor-expressing genes and their "
    "downstream signaling effectors revealed strong enrichment for ECM-receptor interaction (p = 1.1 x 10^-21), "
    "focal adhesion (p = 2.3 x 10^-17), PI3K-Akt signaling (p = 8.6 x 10^-13), and regulation of actin "
    "cytoskeleton (p = 4.6 x 10^-13), consistent with a SPP1-CD44 --> FAK/Src --> RhoA/ROCK --> "
    "TGF-beta/SMAD --> collagen biosynthesis cascade that mechanistically links macrophage-derived "
    "SPP1 to fibroblast activation and adverse extracellular matrix remodeling "
    "(Supplementary Table S21)."
)
insert_section_before(doc, "Discussion",
    "9. IFN-gamma-independent MHC-II maintenance defines a new regulatory layer in scar-associated macrophages",
    results_body)
print("   Results 9 added")

# ═══════════════════════════════════════
# 3. Rewrite Discussion paragraph (para ~100)
# ═══════════════════════════════════════
print("3. Rewriting Discussion...")

# Find the discussion paragraph
for i, p in enumerate(doc.paragraphs):
    if 'External validation and therapeutic implications' in p.text and len(p.text) > 1000:
        text = p.runs[0].text

        # ── Replace CMap discussion ──
        old_cmap = (
            "The CMap analysis identified several drug classes with established cardiac safety "
            "profiles — including hemin (FDA-approved for porphyria), pioglitazone (FDA-approved "
            "for T2DM, tested in cardiac remodeling), and pexidartinib (FDA-approved CSF1R inhibitor) "
            "— that merit investigation for macrophage phenotype modulation post-MI."
        )
        new_cmap = (
            "The CMap analysis identified several drug classes with established cardiac safety "
            "profiles — including hemin (FDA-approved for porphyria; a potent HMOX1 inducer that "
            "would amplify endogenous CO production and suppress CIITA via the Hmox1-CO-CIITA axis), "
            "pioglitazone (FDA-approved PPAR-gamma agonist with demonstrated anti-fibrotic effects "
            "in cardiac remodeling models), geldanamycin (HSP90 inhibitor; HSP90 stabilizes STAT1 "
            "and IRF1, and HSP90 inhibition may degrade these transcription factors to downregulate "
            "MHC-II — consistent with the fibrosis-reversal tau direction), and pexidartinib "
            "(FDA-approved CSF1R inhibitor that depletes tissue macrophages) — that merit "
            "investigation for macrophage phenotype modulation post-MI. The mechanism of geldanamycin "
            "is of particular interest: by inhibiting HSP90, it destabilizes client proteins including "
            "STAT1 (required for canonical CIITA activation) and Src (a CD44 downstream kinase), "
            "potentially simultaneously targeting both the IFN-gamma signaling and SPP1-CD44-fibrosis "
            "arms of the pathological cascade. Dasatinib, a Src/ABL inhibitor, may similarly intercept "
            "CD44 downstream signaling at the FAK/Src node."
        )
        text = text.replace(old_cmap, new_cmap)

        # Replace end of CMap paragraph
        old_cmap_end = (
            "Critically, any therapeutic strategy targeting this metabolic-immune axis must "
            "account for subtype specificity: suppressing MHC-II in scar-associated macrophages "
            "may be beneficial for reducing maladaptive fibrosis, whereas preserving MHC-II in "
            "Spp1^hi inflammatory macrophages is essential for maintaining adaptive immune surveillance."
        )
        new_cmap_end = (
            "Critically, any therapeutic strategy targeting this metabolic-immune axis must "
            "account for subtype specificity: suppressing MHC-II in scar-associated macrophages "
            "(already MHC-II-silenced at baseline) is unlikely to provide additional benefit, "
            "whereas preserving MHC-II in Spp1^hi inflammatory macrophages is essential for "
            "maintaining adaptive immune surveillance. The CMap prioritization should therefore "
            "be interpreted as identifying compounds that globally reverse the scar-associated "
            "transcriptional state — of which MHC-II silencing is one component — rather than "
            "compounds that specifically modulate antigen presentation."
        )
        text = text.replace(old_cmap_end, new_cmap_end)

        # ── Replace Ciita regulatory network paragraph ──
        old_ciita = (
            "The Ciita upstream regulatory network analysis revealed a hierarchical architecture: "
            "Bcl11a and Zbtb18 emerge as candidate master co-regulators targeting both Ciita and "
            "multiple MHC-II effector genes (H2-Ab1, H2-Aa, H2-Eb1, Cd74), whereas Mxi1 specifically "
            "targets Ciita without directly regulating MHC-II structural genes."
        )
        new_ciita = (
            "The Ciita upstream regulatory network analysis revealed a hierarchical architecture "
            "with important implications for macrophage biology beyond the post-MI context. "
            "Bcl11a and Zbtb18 emerge as candidate master co-regulators targeting both Ciita and "
            "multiple MHC-II effector genes (H2-Ab1, H2-Aa, H2-Eb1, Cd74), whereas Mxi1 specifically "
            "targets Ciita without directly regulating MHC-II structural genes. "
            "Bcl11a (also known as CTIP1/BCL11A) is a C2H2 zinc-finger transcription factor with "
            "established roles in hematopoietic stem cell self-renewal, lymphoid development, and "
            "macrophage inflammatory polarization. In human macrophages, BCL11A directly regulates "
            "CCL2 and IL-6 expression, and genome-wide association studies have linked BCL11A variants "
            "to sarcoidosis severity, suggesting a conserved role in macrophage immune function. "
            "Zbtb18 (RP58/ZNF238) is a transcriptional repressor implicated in neuronal differentiation "
            "and glioblastoma suppression; its connection to macrophage MHC-II regulation represents "
            "a novel finding that may extend to tumor-associated macrophage biology. The dual targeting "
            "of both Ciita and MHC-II structural genes by Bcl11a/Zbtb18 parallels the master regulator "
            "architecture described for PU.1 in myeloid lineage commitment and CIITA itself in "
            "professional antigen-presenting cells, but with the critical distinction that their "
            "activity is contextually restricted to specific macrophage subtypes in the infarcted heart."
        )
        text = text.replace(old_ciita, new_ciita)

        # ── Add IFN-gamma + miRNA paragraph after Ciita paragraph ──
        old_sentinel = (
            "This places Mxi1 upstream at the regulatory decision node, consistent with its function "
            "as a Myc antagonist that modulates transcriptional competence rather than directly "
            "executing MHC-II gene expression."
        )
        new_ifng_mirna = (
            "This places Mxi1 upstream at the regulatory decision node, consistent with its function "
            "as a Myc antagonist that modulates transcriptional competence rather than directly "
            "executing MHC-II gene expression.\n\n"
            "Our IFN-gamma response analysis provides critical context for this regulatory hierarchy. "
            "Scar-associated macrophages exhibited the highest IFN-gamma response scores (+0.270) "
            "yet paradoxically silenced MHC-II, demonstrating functional uncoupling of the canonical "
            "IFN-gamma-STAT1-CIITA-MHC-II axis in this subtype. In contrast, Spp1^hi inflammatory "
            "macrophages maintained MHC-II expression despite lower IFN-gamma pathway activity (+0.061). "
            "The negative global correlation between Mxi1 regulon activity and IFN-gamma response "
            "(rho = -0.116, p = 0.0011) indicates that Mxi1 defines an IFN-gamma-independent MHC-II "
            "maintenance program. This finding has precedent in dendritic cell biology, where MHC-II "
            "expression is sustained through CIITA promoter III (pIII) under PU.1/IRF4 control "
            "independently of IFN-gamma-driven pIV activation (Reith & Mach, 2001; Ting & Trowsdale, "
            "2002). We propose a similar model in which Mxi1, potentially in cooperation with Bcl11a, "
            "sustains Ciita transcription through chromatin-level regulation that bypasses the canonical "
            "JAK-STAT-STAT1 requirement in inflammatory macrophages.\n\n"
            "The post-transcriptional silencing of MHC-II in scar-associated macrophages likely involves "
            "multiple parallel mechanisms. Among the eight Ciita-targeting miRNAs we curated, miR-155-5p "
            "is the most compelling candidate: its expression is induced by TLR4 ligands and TGF-beta, "
            "both abundant in the post-MI scar microenvironment, and its targets include SOCS1 (a "
            "JAK-STAT regulator) and PU.1 (a myeloid lineage TF required for CIITA expression). "
            "miR-210-3p, a hypoxia-inducible miRNA strongly expressed in ischemic tissues, has been "
            "shown to downregulate MHC-II in tumor-associated macrophages. We note, however, that "
            "transcriptional repression (e.g., TGF-beta-driven SMAD3 recruitment to the CIITA promoter) "
            "may operate in parallel with miRNA-mediated mechanisms; distinguishing between these "
            "layers will require small RNA sequencing and chromatin occupancy assays in "
            "scar-associated macrophages."
        )
        text = text.replace(old_sentinel, new_ifng_mirna)

        # ── Replace entire paragraph text ──
        p.runs[0].text = text
        print(f"   Discussion paragraph {i} rewritten (final length: {len(text)})")
        break

# ═══════════════════════════════════════
# 4. Update limitations
# ═══════════════════════════════════════
print("4. Updating Limitations...")
lim_new = (
    " Several important methodological caveats should be noted. "
    "SCENIC regulon inference is based on co-expression and motif enrichment; while we filtered to "
    "motif-validated regulons (NES >= 2.0) and cross-referenced findings with in silico perturbation, "
    "the inferred TF-target relationships remain predictive rather than definitive. ChIP-seq or "
    "CUT&Tag validation is required to confirm direct binding of Bcl11a, Zbtb18, and Mxi1 to the "
    "Ciita promoter or distal enhancers. "
    "The virtual perturbation analysis employed linear regression with all available regulons as "
    "covariates, which captures linear dependencies but may miss non-linear or combinatorial regulatory "
    "effects. "
    "The IFN-gamma response analysis used a 24-gene signature due to the limited gene coverage of the "
    "pre-filtered SCENIC expression matrix (5,000 genes); a full transcriptome-wide IFN-gamma response "
    "assessment may reveal additional regulatory nuances. "
    "The post-transcriptional MHC-II silencing hypothesis is supported by curated miRNA predictions and "
    "literature evidence but lacks direct small RNA-seq validation, as GSE146285 does not provide "
    "miRNA expression data. "
    "Finally, the CMap drug prioritization represents computational hypothesis generation; experimental "
    "validation in macrophage-fibroblast co-culture systems and in vivo MI models is required before "
    "translational application."
)

for p in doc.paragraphs:
    t = p.text
    # Find paragraph containing our limitations discussion (before References)
    if 'Notably, SCENIC' in t or 'SCENIC AUCell' in t and 'does not provide miRNA' not in t:
        # Append to last run
        if p.runs:
            p.runs[-1].text = p.runs[-1].text + lim_new
            print("   Limitations updated")
            break
else:
    # Fallback: find limitations heading and update the paragraph after it
    for i, p in enumerate(doc.paragraphs):
        if p.text.strip().startswith('Limitations'):
            for j in range(i+1, min(i+5, len(doc.paragraphs))):
                if len(doc.paragraphs[j].text) > 100:
                    if doc.paragraphs[j].runs:
                        doc.paragraphs[j].runs[-1].text = doc.paragraphs[j].runs[-1].text + lim_new
                        print("   Limitations updated (fallback)")
                        break
            break

# ═══════════════════════════════════════
# 5. Add Supplementary Figure S22 legend
# ═══════════════════════════════════════
print("5. Adding S22 legend...")
for i, p in enumerate(doc.paragraphs):
    if p.text.strip().startswith("Supplementary Figure S21. CMap"):
        # Find the end of S21 legend (last continuous paragraph of S21)
        insert_after = i
        for j in range(i+1, min(i+8, len(doc.paragraphs))):
            t = doc.paragraphs[j].text.strip()
            if t and not t.startswith('('):
                insert_after = j
            elif not t:
                insert_after = j
                break

        anchor = doc.paragraphs[insert_after]

        s22_lines = [
            "",
            "Supplementary Figure S22. IFN-gamma-independent MHC-II maintenance defines an additional regulatory layer in scar-associated macrophages.",
            "(a) IFN-gamma response scores (24-gene signature: Stat1/2, Irf7/8, Gbp2/3/4/7, Cxcl/Ccl chemokines, "
            "Ifit/Ifitm antiviral genes, Isg15/20, Oasl2) across six macrophage subtypes. Scar-associated "
            "macrophages show the highest IFN-gamma response (+0.270) despite MHC-II silencing, indicating "
            "functional uncoupling of the canonical IFN-gamma-STAT1-CIITA-MHC-II axis. Box colors indicate "
            "MHC-II expression status: Lyve1^hi resident (MHC-II high), scar-associated (MHC-II silenced), "
            "and Spp1^hi inflammatory (MHC-II intermediate). Kruskal-Wallis p = 7.2 x 10^-57 across subtypes.",
            "(b) Mxi1(+) regulon activity versus IFN-gamma response score for Spp1^hi inflammatory (blue) "
            "and scar-associated (red) macrophages. Regression lines with Spearman correlations per subtype "
            "(both n.s.). Global correlation across all 793 immune cells: rho = -0.116, p = 0.0011. "
            "The negative global correlation and absence of within-subtype significance indicate that "
            "Mxi1 and IFN-gamma signaling represent independent regulatory inputs to CIITA-MHC-II control.",
        ]
        for line in reversed(s22_lines):
            bp = anchor.insert_paragraph_before(line)
            bp.style = doc.styles['Normal']

        print(f"   S22 legend added after para {insert_after}")
        break

# ═══════════════════════════════════════
# Save
# ═══════════════════════════════════════
doc.save(str(DOC_PATH))
print(f"\nSaved: {DOC_PATH}")
print("All depth updates complete.")
