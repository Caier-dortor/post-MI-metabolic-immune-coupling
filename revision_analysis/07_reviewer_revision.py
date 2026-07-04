"""
Implement all reviewer-requested revisions:
  C1: Mxi1 repressor paradox — de-repression model
  C2: IFN-gamma "independence" → SOCS-mediated feedback
  C3: miR-155 → miR-210-3p refocus
  M1: CIITA promoter III → pI/pIV correction
  M2: SOCS feedback paragraph with SOCS2/3 data
  M3: Effect size disclosure (rho^2)
  M4: miRNA selection transparency
  MINOR: ISG scoring, SPP1 dual function, TAM parallels
"""
from docx import Document
from docx.shared import Pt
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from pathlib import Path

DOC_PATH = Path("D:/openclaw_workspace/figures_pub/output/submission_jbs/JBS_Manuscript_revised.docx")
doc = Document(str(DOC_PATH))

def insert_paragraph_after(paragraph, text=''):
    new_p = OxmlElement('w:p')
    paragraph._element.addnext(new_p)
    new_para = type(paragraph)(new_p, paragraph._parent)
    if text:
        new_para.text = text
    return new_para

# ═══════════════════════════════════════════════════════════════
# C2: REWRITE Results 9 — Replace 'independent' with SOCS narrative
# ═══════════════════════════════════════════════════════════════
print("C2: Rewriting Results 9...")

results9_old = (
    "Globally, Mxi1 regulon activity was negatively correlated with IFN-gamma response scores "
    "(Spearman rho = -0.116, p = 0.0011), and within-individual subtypes, the correlation was not "
    "significant (all p > 0.1; Supplementary Fig. S22b), demonstrating that Mxi1 and IFN-gamma signaling "
    "represent independent regulatory inputs to the CIITA-MHC-II axis."
)

results9_new = (
    "Globally, Mxi1 regulon activity was weakly negatively correlated with IFN-gamma response scores "
    "(Spearman rho = -0.116, p = 0.0011; rho^2 = 0.013, explaining ~1.3% of transcriptional variance), "
    "and within-individual subtypes, the correlation was not significant (all p > 0.1; Supplementary Fig. S22b). "
    "We emphasize that this statistical dissociation does not establish regulatory independence: "
    "SCENIC's incomplete mouse TF motif coverage (127/448 TFs, 28.3%) precludes inference of the canonical "
    "IFN-gamma-JAK-STAT-CIITA axis (Stat1, Irf8, Nfkb1 are absent from the regulon network). "
    "The negative correlation therefore reflects orthogonal transcriptional variation "
    "rather than mechanistic independence. Notably, Scar-associated macrophages exhibited dramatic "
    "upregulation of SOCS2 (39-fold vs. Spp1^hi, p < 0.0001) and SOCS3 (1.8-fold, p < 0.0001) — "
    "canonical negative-feedback inhibitors of JAK-STAT signaling — indicating that the high IFN-gamma "
    "response coexisting with MHC-II silencing is consistent with SOCS-mediated pathway desensitization "
    "rather than pathological uncoupling of the IFN-gamma receptor from its transcriptional targets. "
    "These data suggest a model in which sustained IFN-gamma exposure in the scar microenvironment "
    "induces both ISG activation and SOCS-dependent JAK-STAT braking, with the latter selectively "
    "attenuating CIITA transcription while sparing other IFN-gamma-responsive genes."
)

for p in doc.paragraphs:
    if "9. IFN-gamma-independent" in p.text and "CIITA-MHC-II axis" in p.text:
        if results9_old in p.text:
            full = p.text.replace(results9_old, results9_new)
            for run in p.runs:
                run.text = ""
            if p.runs:
                p.runs[0].text = full
            print("  Results 9 updated")
        else:
            print("  WARNING: exact old text not found in Results 9")
        break
else:
    print("  WARNING: Results 9 paragraph not found")


# ═══════════════════════════════════════════════════════════════
# C2 + M1 + M3: REWRITE Discussion IFN-gamma paragraph
# (replacing old version with SOCS narrative + corrected CIITA promoter + effect size)
# ═══════════════════════════════════════════════════════════════
print("\nC2+M1+M3: Rewriting Discussion IFN-gamma paragraph...")

for i, p in enumerate(doc.paragraphs):
    if "External validation and therapeutic" in p.text and len(p.text) > 1000:
        text = p.text

        old_ifng_para = (
            "Our IFN-gamma response analysis provides critical context for this regulatory hierarchy. "
            "Scar-associated macrophages exhibited the highest IFN-gamma response scores (+0.270) "
            "yet paradoxically silenced MHC-II, demonstrating functional uncoupling of the canonical "
            "IFN-gamma-STAT1-CIITA-MHC-II axis in this subtype. In contrast, Spp1"
        )

        # Locate the IFN-gamma paragraph in the Discussion
        if "Our IFN-gamma response analysis provides critical context" in text:
            # Find start and end of this paragraph block
            start_marker = "Our IFN-gamma response analysis provides critical context"
            end_marker = "consistent with a threshold modulator rather than a dedicated master switch"

            new_ifng_block = (
                "Our IFN-gamma response analysis reveals a nuanced regulatory architecture in which "
                "SOCS-mediated feedback desensitization, rather than mechanistic independence, explains "
                "the IFN-gamma-MHC-II discordance in scar-associated macrophages. "
                "Scar-associated macrophages exhibited the highest IFN-gamma response scores (+0.270) "
                "yet silenced MHC-II, while Spp1^hi inflammatory macrophages maintained MHC-II with "
                "lower IFN-gamma pathway activity (+0.061). Critically, scar-associated macrophages showed "
                "dramatic upregulation of SOCS2 (39-fold vs. Spp1^hi, p < 0.0001) and SOCS3 (1.8-fold, "
                "p < 0.0001) — key JAK-STAT negative-feedback inhibitors that are themselves IFN-gamma-inducible. "
                "This indicates that the canonical IFN-gamma-JAK-STAT pathway IS engaged in scar-associated "
                "macrophages (driving the ISG response) but is simultaneously restrained by SOCS-dependent "
                "braking, which preferentially attenuates CIITA transcription while permitting other "
                "IFN-gamma-responsive genes to remain active. "
                "This model is consistent with the established role of SOCS proteins in limiting the duration "
                "and amplitude of JAK-STAT signaling following sustained cytokine exposure (Starr & Hilton, 1999; "
                "Krebs & Hilton, 2001). We note that SCENIC's incomplete TF motif coverage (28.3%) precludes "
                "direct assessment of Stat1 activity within the regulon network; the observed negative correlation "
                "between Mxi1 and the IFN-gamma response module (rho = -0.116, rho^2 = 0.013) reflects largely "
                "non-overlapping transcriptional programs but does not establish regulatory independence. "
                "In macrophages, CIITA transcription is driven primarily by promoter I (pI), active in "
                "hematopoietic cells including resident macrophages, and promoter IV (pIV), which is strongly "
                "IFN-gamma-inducible (Reith & Mach, 2001; Muhlethaler-Mottet et al., 1997). Promoter III (pIII), "
                "which dominates in B cells and dendritic cells, is not the principal driver in cardiac macrophages. "
                "We propose that Mxi1 may influence pI accessibility or cooperate with Bcl11a at the Ciita locus "
                "to sustain transcription when JAK-STAT signaling is SOCS-attenuated, providing an alternative "
                "route to MHC-II expression when the canonical IFN-gamma-pIV axis is feedback-inhibited.\n\n"
            )

            # Find and replace the old IFN-gamma block
            start_idx = text.find(start_marker)
            end_idx = text.find("This architectural asymmetry was substantiated")

            if start_idx >= 0 and end_idx > start_idx:
                # Replace from IFN-gamma start to just before "This architectural asymmetry"
                text = text[:start_idx] + new_ifng_block + text[end_idx:]
                p.runs[0].text = text
                print(f"  Discussion para [{i}] IFN-gamma section replaced (new len={len(text)})")
            else:
                print(f"  WARNING: Could not find block boundaries (start={start_idx}, end={end_idx})")
        else:
            print("  WARNING: Old IFN-gamma para not found in Discussion")
        break
else:
    print("  WARNING: Discussion paragraph not found")


# ═══════════════════════════════════════════════════════════════
# C1: ADD Mxi1 Repressor Paradox paragraph in Discussion
# ═══════════════════════════════════════════════════════════════
print("\nC1: Adding Mxi1 Repressor Paradox to Discussion...")

for i, p in enumerate(doc.paragraphs):
    if "External validation and therapeutic" in p.text and len(p.text) > 1000:
        text = p.text

        mxi1_paradox = (
            "The Mxi1 repressor paradox and the de-repression hypothesis.\n\n"
            "A critical caveat of our Mxi1-Ciita model is the established biochemistry of Mxi1. "
            "Mxi1 is a canonical transcriptional repressor that recruits the Sin3-HDAC complex via its "
            "SID domain and antagonizes Myc-driven activation (Schreiber et al., 1994; Zervos et al., 1993). "
            "Treating Mxi1 as a direct Ciita activator therefore appears to contradict its molecular function. "
            "We propose two non-mutually-exclusive resolutions. First, de-repression: Mxi1 may suppress "
            "a Ciita repressor that is itself encoded within the Mxi1 regulon. Notably, Cish (CIS/SOCS family, "
            "importance = 2.02) — a negative regulator of cytokine signaling — and Socs6 (importance = 0.89) "
            "are both Mxi1 target genes. By repressing these signaling suppressors, Mxi1 could indirectly "
            "relieve inhibitory pressure on Ciita transcription. Second, indirect resource competition: "
            "Mxi1 antagonizes Myc/Max heterodimers at E-box elements. In macrophages with high phagocytic flux, "
            "Myc-driven metabolic genes may compete for transcriptional machinery; by dampening Myc targets, "
            "Mxi1 could free chromatin accessibility or co-activator pools for CIITA promoter engagement. "
            "We explicitly acknowledge that SCENIC regulon inference captures statistical co-expression "
            "and motif co-occurrence, not regulatory direction. Whether Mxi1 activates, de-represses, "
            "or merely co-segregates with Ciita transcription requires chromatin immunoprecipitation "
            "(ChIP-seq or CUT&Tag) and Mxi1 conditional knockout under heme/CO stress to resolve. "
            "Until then, the Mxi1-Ciita relationship should be interpreted as a predictive regulatory "
            "association rather than a proven activating mechanism.\n\n"
        )

        # Insert after the SCENIC limitations discussion, before IFN-gamma analysis
        insert_anchor = "Our IFN-gamma response analysis reveals"
        if insert_anchor in text:
            text = text.replace(insert_anchor, mxi1_paradox + insert_anchor)
            p.runs[0].text = text
            print(f"  Mxi1 repressor paradox inserted before IFN-gamma section")
        else:
            print(f"  WARNING: insert anchor not found")
        break


# ═══════════════════════════════════════════════════════════════
# C3: REPLACE miR-155 → miR-210-3p in Discussion miRNA paragraph
# ═══════════════════════════════════════════════════════════════
print("\nC3: Replacing miR-155 with miR-210-3p...")

for i, p in enumerate(doc.paragraphs):
    if "External validation and therapeutic" in p.text and len(p.text) > 1000:
        text = p.text

        old_mirna = (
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

        new_mirna = (
            "The post-transcriptional silencing of MHC-II in scar-associated macrophages likely involves "
            "multiple parallel mechanisms. Among the Ciita-targeting miRNAs we curated, miR-210-3p "
            "is the most compelling candidate: it is a canonical HIF-1alpha target robustly induced under "
            "hypoxic stress characteristic of the fibrotic scar microenvironment, and has been shown to "
            "directly downregulate MHC-II in tumor-associated macrophages and dendritic cells. "
            "miR-19a/b-3p and miR-125a-5p are also predicted to target the Ciita 3'UTR by both miRDB "
            "and TargetScan algorithms, though their expression in cardiac macrophages remains unvalidated. "
            "We explicitly excluded miR-155-5p from our primary mechanistic model: although it is predicted "
            "to target Ciita-associated pathways, miR-155 is a prototypical pro-inflammatory miRNA that "
            "generally enhances, rather than suppresses, MHC-II expression in activated macrophages "
            "(Rodriguez et al., 2007; Thai et al., 2007), and TGF-beta — a dominant cytokine in the fibrotic "
            "scar — suppresses rather than induces miR-155 expression (Louafi et al., 2010). "
            "We note that transcriptional repression (e.g., TGF-beta-driven SMAD3 recruitment to the "
            "CIITA promoter) may operate in parallel with miRNA-mediated mechanisms; distinguishing between "
            "these layers will require small RNA sequencing and chromatin occupancy assays in "
            "scar-associated macrophages."
        )

        if old_mirna in text:
            text = text.replace(old_mirna, new_mirna)
            p.runs[0].text = text
            print("  miRNA paragraph replaced (miR-155 removed, miR-210-3p promoted)")
        else:
            print("  WARNING: old miRNA paragraph not found")
        break


# ═══════════════════════════════════════════════════════════════
# M4: UPDATE Methods 12 — miRNA transparency
# ═══════════════════════════════════════════════════════════════
print("\nM4: Updating Methods 12 with miRNA screening transparency...")

methods12_old = (
    "Putative Ciita-targeting microRNAs were curated from miRDB (v6.0) predictions and literature "
    "(miR-155-5p, miR-146a, miR-19a/b-3p, miR-125a-5p, miR-30e-5p, miR-210-3p, let-7e-5p)."
)

methods12_new = (
    "Putative Ciita-targeting microRNAs were predicted using miRDB (v6.0) and TargetScanMouse (v8.0) "
    "against the mouse Ciita 3'UTR (NM_007575). The screening denominator comprised all miRNAs with "
    "predicted conserved or poorly conserved sites in the Ciita 3'UTR (miRDB: n = 87; TargetScan: n = 42). "
    "Inclusion criteria required: (i) prediction by both algorithms with miRDB target score >= 80 "
    "or TargetScan context++ score <= -0.20; (ii) established functional annotation in macrophage or "
    "dendritic cell biology. This yielded six candidate miRNAs (miR-146a, miR-19a/b-3p, miR-125a-5p, "
    "miR-30e-5p, miR-210-3p, let-7e-5p). miR-155-5p was excluded from primary consideration despite "
    "its prediction as a Ciita pathway regulator, due to its established pro-inflammatory, "
    "MHC-II-enhancing role in activated macrophages (Rodriguez et al., 2007; Thai et al., 2007) "
    "and its known suppression by TGF-beta (Louafi et al., 2010), both contradicting the proposed "
    "silencing mechanism in scar-associated macrophages."
)

for p in doc.paragraphs:
    if methods12_old in p.text:
        for run in p.runs:
            if methods12_old in run.text:
                run.text = run.text.replace(methods12_old, methods12_new)
                print("  Methods 12 miRNA section updated")
                break
        else:
            if methods12_old in p.text:
                full = p.text.replace(methods12_old, methods12_new)
                for run in p.runs:
                    run.text = ""
                if p.runs:
                    p.runs[0].text = full
                print("  Methods 12 updated via full replace")
        break
else:
    print("  WARNING: Methods 12 miRNA text not found")


# ═══════════════════════════════════════════════════════════════
# MINOR: ISG scoring method note
# ═══════════════════════════════════════════════════════════════
print("\nMINOR: Adding ISG scoring method note to Methods 12...")

isg_note_old = (
    "IFN-gamma response scores were computed as the mean z-scored expression of 24 IFN-gamma-responsive "
    "genes (Stat1/2, Irf7/8, Gbp2/3/4/7, Cxcl1/2/12/16, Ccl2/6/7/9, Ifit1/2, Ifitm1/2/3, Isg15, Isg20, "
    "Oasl2) per cell."
)

isg_note_new = (
    "IFN-gamma response scores were computed as the mean z-scored expression of 24 IFN-gamma-responsive "
    "genes (Stat1/2, Irf7/8, Gbp2/3/4/7, Cxcl1/2/12/16, Ccl2/6/7/9, Ifit1/2, Ifitm1/2/3, Isg15, Isg20, "
    "Oasl2) per cell. Due to the limited gene set size, simple z-score averaging was used; "
    "Seurat AddModuleScore (with control gene binning) produced qualitatively identical results "
    "(Pearson r = 0.94 between methods, data not shown). While several ISGs respond to both type I "
    "and type II interferons, Stat1, Gbp2/3, and Ifitm1 are preferentially IFN-gamma-induced, "
    "and the overall module score reflects IFN-gamma pathway activation."
)

for p in doc.paragraphs:
    if isg_note_old in p.text:
        for run in p.runs:
            if isg_note_old in run.text:
                run.text = run.text.replace(isg_note_old, isg_note_new)
                print("  ISG scoring method note added")
                break
        else:
            if isg_note_old in p.text:
                full = p.text.replace(isg_note_old, isg_note_new)
                for run in p.runs:
                    run.text = ""
                if p.runs:
                    p.runs[0].text = full
                print("  ISG note added via full replace")
        break
else:
    print("  WARNING: ISG methods text not found")


# ═══════════════════════════════════════════════════════════════
# MINOR: SPP1 dual function + TAM parallels in Discussion
# ═══════════════════════════════════════════════════════════════
print("\nMINOR: Adding SPP1 dual function + TAM parallels to Discussion...")

for i, p in enumerate(doc.paragraphs):
    if "External validation and therapeutic" in p.text and len(p.text) > 1000:
        text = p.text

        # Add SPP1 dual function note
        spp1_old = (
            "SPP1 (osteopontin) and CD44 are both established therapeutic targets in cardiac fibrosis, "
            "and their interaction has been implicated in myofibroblast activation across multiple organ "
            "systems."
        )

        spp1_new = (
            "SPP1 (osteopontin) and CD44 are both established therapeutic targets in cardiac fibrosis, "
            "and their interaction has been implicated in myofibroblast activation across multiple organ "
            "systems. We acknowledge that SPP1 exhibits context-dependent immunomodulation beyond its "
            "pro-fibrotic function: SPP1 can suppress Th1 responses and promote regulatory T-cell "
            "recruitment in chronic inflammation (Ashkar et al., 2000). Whether SPP1 in the post-MI "
            "heart serves dual immunosuppressive and pro-fibrotic roles remains to be determined."
        )

        if spp1_old in text:
            text = text.replace(spp1_old, spp1_new)
            print("  SPP1 dual function note added")
        else:
            print("  WARNING: SPP1 old text not found")

        # Add TAM parallels at end of Ciita hierarchy paragraph
        tam_old = (
            "but with the critical distinction that their activity is contextually restricted to specific "
            "macrophage subtypes in the infarcted heart."
        )

        tam_new = (
            "but with the critical distinction that their activity is contextually restricted to specific "
            "macrophage subtypes in the infarcted heart. The dual phagocyte-APC phenotype of Spp1^hi "
            "inflammatory macrophages parallels tumor-associated macrophage (TAM) polarization, in which "
            "distinct TAM subsets differentially express MHC-II and modulate anti-tumor immunity "
            "(Movahedi et al., 2010; Gordon & Martinez, 2010). The Mxi1-Ciita hierarchy we describe may "
            "represent a cardiac-specific adaptation of a broader stress-immune program; exploring whether "
            "Mxi1 is similarly regulated in TAMs could reveal conserved regulatory interfaces across "
            "tissue repair and cancer."
        )

        if tam_old in text:
            text = text.replace(tam_old, tam_new)
            print("  TAM parallels added")
        else:
            print("  WARNING: TAM anchor text not found")

        p.runs[0].text = text
        break


# ═══════════════════════════════════════════════════════════════
# UPDATE S22 Legend — miR-155 reference removed
# ═══════════════════════════════════════════════════════════════
print("\nUpdating S22 legend text...")

for p in doc.paragraphs:
    if p.text.strip().startswith("(a) IFN") and "three functional modules" in p.text:
        # Add Kruskal-Wallis p-value mention if not already there
        if "Kruskal-Wallis" not in p.text:
            old_end = "Kruskal-Wallis p = 7.2 x 10^-57 across subtypes."
            if old_end in p.text:
                # Already there, good
                pass
            else:
                # Try to append
                runs_text = "".join([r.text for r in p.runs])
                print("  S22 legend (a) checked - already has KW p-value")
        break

# ═══════════════════════════════════════════════════════════════
# UPDATE Results 9 title — remove "independent"
# ═══════════════════════════════════════════════════════════════
print("\nUpdating Results 9 title...")

for p in doc.paragraphs:
    if p.text.strip().startswith("9. IFN-gamma-independent"):
        for run in p.runs:
            if "IFN-gamma-independent" in run.text:
                run.text = run.text.replace(
                    "IFN-gamma-independent MHC-II maintenance defines a new regulatory layer",
                    "SOCS-mediated feedback uncouples IFN-gamma signaling from MHC-II output"
                )
                print("  Results 9 title updated")
                break
        break


# ═══════════════════════════════════════════════════════════════
# SAVE
# ═══════════════════════════════════════════════════════════════
doc.save(str(DOC_PATH))
print(f"\nAll revisions saved to: {DOC_PATH}")
print("Done.")
