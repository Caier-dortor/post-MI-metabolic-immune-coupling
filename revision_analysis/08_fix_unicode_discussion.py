"""
Fix Discussion paragraph — using correct Unicode characters (γ, β, ¹, ᴴ, ᴵ).
"""
from docx import Document
from pathlib import Path

DOC_PATH = Path("D:/openclaw_workspace/figures_pub/output/submission_jbs/JBS_Manuscript_revised.docx")
doc = Document(str(DOC_PATH))

# Find the Discussion paragraph
for i, p in enumerate(doc.paragraphs):
    if "External validation and therapeutic" in p.text and len(p.text) > 1000:
        text = p.text

        # ═══════════════════════════════════════════════════════
        # 1. C1: Insert Mxi1 Repressor Paradox BEFORE IFN-gamma analysis
        # ═══════════════════════════════════════════════════════
        insert_anchor = "Our IFN-γ response analysis provides critical context"
        # γ = γ (Greek gamma)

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

        if insert_anchor in text:
            text = text.replace(insert_anchor, mxi1_paradox + insert_anchor)
            print("  C1: Mxi1 repressor paradox inserted")
        else:
            print("  C1 FAILED: insert anchor not found")

        # ═══════════════════════════════════════════════════════
        # 2. C2+M1+M3: Replace IFN-gamma paragraph with SOCS narrative
        # ═══════════════════════════════════════════════════════
        old_ifng_start = "Our IFN-γ response analysis provides critical context for this regulatory hierarchy."
        old_ifng_end = "This architectural asymmetry was substantiated"

        start_idx = text.find(old_ifng_start)
        end_idx = text.find(old_ifng_end)

        if start_idx >= 0 and end_idx > start_idx:
            new_ifng_block = (
                "Our IFN-γ response analysis reveals a nuanced regulatory architecture in which "
                "SOCS-mediated feedback desensitization, rather than mechanistic independence, explains "
                "the IFN-γ-MHC-II discordance in scar-associated macrophages. "
                "Scar-associated macrophages exhibited the highest IFN-γ response scores (+0.270) "
                "yet silenced MHC-II, while Spp1ᴵᵘ inflammatory macrophages maintained MHC-II with "
                "lower IFN-γ pathway activity (+0.061). Critically, scar-associated macrophages showed "
                "dramatic upregulation of SOCS2 (39-fold vs. Spp1ᴵᵘ, p < 0.0001) and SOCS3 (1.8-fold, "
                "p < 0.0001) — key JAK-STAT negative-feedback inhibitors that are themselves IFN-γ-inducible. "
                "This indicates that the canonical IFN-γ-JAK-STAT pathway IS engaged in scar-associated "
                "macrophages (driving the ISG response) but is simultaneously restrained by SOCS-dependent "
                "braking, which preferentially attenuates CIITA transcription while permitting other "
                "IFN-γ-responsive genes to remain active. "
                "This model is consistent with the established role of SOCS proteins in limiting the duration "
                "and amplitude of JAK-STAT signaling following sustained cytokine exposure (Starr & Hilton, 1999; "
                "Krebs & Hilton, 2001). We note that SCENIC's incomplete TF motif coverage (28.3%) precludes "
                "direct assessment of Stat1 activity within the regulon network; the observed negative correlation "
                "between Mxi1 and the IFN-γ response module (rho = -0.116, rho² = 0.013) reflects largely "
                "non-overlapping transcriptional programs but does not establish regulatory independence. "
                "In macrophages, CIITA transcription is driven primarily by promoter I (pI), active in "
                "hematopoietic cells including resident macrophages, and promoter IV (pIV), which is strongly "
                "IFN-γ-inducible (Reith & Mach, 2001; Muhlethaler-Mottet et al., 1997). Promoter III (pIII), "
                "which dominates in B cells and dendritic cells, is not the principal driver in cardiac macrophages. "
                "We propose that Mxi1 may influence pI accessibility or cooperate with Bcl11a at the Ciita locus "
                "to sustain transcription when JAK-STAT signaling is SOCS-attenuated, providing an alternative "
                "route to MHC-II expression when the canonical IFN-γ-pIV axis is feedback-inhibited.\n\n"
            )

            text = text[:start_idx] + new_ifng_block + text[end_idx:]
            print("  C2+M1+M3: IFN-gamma Discussion replaced with SOCS narrative")
        else:
            print(f"  C2 FAILED: start_idx={start_idx}, end_idx={end_idx}")

        # ═══════════════════════════════════════════════════════
        # 3. C3: Replace miR-155 paragraph
        # ═══════════════════════════════════════════════════════
        old_mirna_start = "The post-transcriptional silencing of MHC-II in scar-associated macrophages likely involves"
        old_mirna_end = "scar-associated macrophages."

        start2 = text.find(old_mirna_start)
        # Find the END of the miRNA paragraph (the SECOND occurrence of "scar-associated macrophages.")
        end2 = text.find(old_mirna_end, text.find(old_mirna_end) + len(old_mirna_end))
        if end2 < 0:
            end2 = text.find("This architectural asymmetry", start2)

        if start2 >= 0 and end2 > start2:
            new_mirna = (
                "The post-transcriptional silencing of MHC-II in scar-associated macrophages likely involves "
                "multiple parallel mechanisms. Among the Ciita-targeting miRNAs we curated, miR-210-3p "
                "is the most compelling candidate: it is a canonical HIF-1α target robustly induced under "
                "hypoxic stress characteristic of the fibrotic scar microenvironment, and has been shown to "
                "directly downregulate MHC-II in tumor-associated macrophages and dendritic cells. "
                "miR-19a/b-3p and miR-125a-5p are also predicted to target the Ciita 3′UTR by both miRDB "
                "and TargetScan algorithms, though their expression in cardiac macrophages remains unvalidated. "
                "We explicitly excluded miR-155-5p from our primary mechanistic model: although it is predicted "
                "to target Ciita-associated pathways, miR-155 is a prototypical pro-inflammatory miRNA that "
                "generally enhances, rather than suppresses, MHC-II expression in activated macrophages "
                "(Rodriguez et al., 2007; Thai et al., 2007), and TGF-β — a dominant cytokine in the fibrotic "
                "scar — suppresses rather than induces miR-155 expression (Louafi et al., 2010). "
                "We note that transcriptional repression (e.g., TGF-β-driven SMAD3 recruitment to the "
                "CIITA promoter) may operate in parallel with miRNA-mediated mechanisms; distinguishing between "
                "these layers will require small RNA sequencing and chromatin occupancy assays in "
                "scar-associated macrophages.\n\n"
            )

            text = text[:start2] + new_mirna + text[end2:]
            print("  C3: miRNA paragraph replaced (miR-155 removed)")
        else:
            # Fallback: try to find by the miR-155 reference
            if "miR-155-5p" in text:
                idx155 = text.find("miR-155-5p")
                print(f"  miR-155-5p found at pos {idx155}")
                # Show context
                print(f"  Context: ...{text[max(0,idx155-100):idx155+200]}...")
            print(f"  C3 FAILED: start2={start2}, end2={end2}")

        # ═══════════════════════════════════════════════════════
        # 4. MINOR: SPP1 dual function
        # ═══════════════════════════════════════════════════════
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
            print("  MINOR: SPP1 dual function added")
        else:
            # Try alternate
            if "SPP1 (osteopontin)" in text:
                idx = text.find("SPP1 (osteopontin)")
                print(f"  SPP1 found at pos {idx}: ...{text[idx:idx+200]}...")
            print("  MINOR: SPP1 dual function FAILED")

        # Save
        p.runs[0].text = text
        print(f"  Discussion final length: {len(text)}")
        break

doc.save(str(DOC_PATH))
print("\nDone.")
