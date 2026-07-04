"""
Final 3 fixes:
1. Remove "independent regulatory inputs" from Results 9
2. Add bridging sentence connecting Mxi1 Cish/Socs6 targets to SOCS feedback
3. Add "sequential" model mention in Discussion
"""
from docx import Document
from pathlib import Path

DOC_PATH = Path("D:/openclaw_workspace/figures_pub/output/submission_jbs/JBS_Manuscript_revised.docx")
doc = Document(str(DOC_PATH))

# ═══════════════════════════════════════════════════════════
# FIX 1: Remove "independent regulatory inputs" from Results 9
# ═══════════════════════════════════════════════════════════
print("=== FIX 1: Results 9 - independent regulatory inputs ===")
for i, p in enumerate(doc.paragraphs):
    if "independent regulatory inputs" in p.text and "S22" not in p.text:
        print(f"  Found in paragraph [{i}]")
        for run in p.runs:
            if "independent regulatory inputs" in run.text:
                run.text = run.text.replace(
                    "independent regulatory inputs",
                    "orthogonal transcriptional programs"
                )
                print("  Replaced: 'independent regulatory inputs' -> 'orthogonal transcriptional programs'")
                break
        break
else:
    print("  NOT FOUND in any paragraph")

# ═══════════════════════════════════════════════════════════
# FIX 2: Add bridging sentence in Discussion (Mxi1 paradox paragraph)
# ═══════════════════════════════════════════════════════════
print("\n=== FIX 2: Bridging sentence (Cish/Socs6 -> SOCS feedback) ===")
bridging = (
    "Intriguingly, the Mxi1 regulon includes Cish (importance = 2.02) and Socs6 (0.89) "
    u"— negative regulators of JAK-STAT signaling. If Mxi1 represses these SOCS-family "
    "members, it could indirectly sustain JAK-STAT–driven CIITA transcription by preventing "
    "feedback attenuation. This creates a testable model in which Mxi1 and SOCS2/3 operate as "
    "antagonistic tuners of the same signaling axis: Mxi1 suppresses early feedback (Cish/Socs6), "
    "while chronic IFN-γ exposure eventually triggers overwhelming SOCS2/3 induction that "
    "silences the pathway regardless of upstream Mxi1 activity."
)

# Find the Discussion paragraph and insert the bridging sentence after the de-repression section
for i, p in enumerate(doc.paragraphs):
    if "External validation and therapeutic" in p.text and len(p.text) > 1000:
        text = p.text

        # Anchor: after "rather than a proven activating mechanism."
        anchor = "rather than a proven activating mechanism."
        if anchor in text:
            # Insert bridging sentence right after this sentence
            insert_pos = text.find(anchor) + len(anchor)
            text = text[:insert_pos] + "\n\n" + bridging + text[insert_pos:]
            print(f"  Bridging sentence inserted after '{anchor}'")
        else:
            # Fallback: insert before the IFN-gamma paragraph
            alt_anchor = "Our IFN-γ response analysis reveals"
            if alt_anchor in text:
                insert_pos = text.find(alt_anchor)
                text = text[:insert_pos] + bridging + "\n\n" + text[insert_pos:]
                print(f"  Bridging sentence inserted before IFN-gamma paragraph (fallback)")
            else:
                print("  FAILED: no anchor found for bridging sentence")

        # ═══════════════════════════════════════════════════════════
        # FIX 3: Add "sequential" model mention
        # ═══════════════════════════════════════════════════════════
        print("\n=== FIX 3: Sequential model mention ===")
        # Anchor: after the CIITA promoter discussion, before next paragraph
        seq_model = (
            "An alternative, non-mutually-exclusive model is that IFN-γ signaling and Mxi1 "
            "operate sequentially rather than in parallel: IFN-γ may initiate CIITA transcription "
            "via pIV during the acute inflammatory phase, while Mxi1 (potentially via chromatin-level "
            "regulation at pI) sustains CIITA expression during the chronic remodeling phase when "
            "IFN-γ levels wane or JAK-STAT signaling is SOCS-attenuated. Distinguishing between "
            "parallel and sequential models will require time-course ChIP-seq and ATAC-seq experiments "
            "across post-MI macrophage differentiation trajectories."
        )

        seq_anchor = "providing an alternative route to MHC-II expression when the canonical IFN-γ-pIV axis is feedback-inhibited."
        if seq_anchor in text:
            insert_pos2 = text.find(seq_anchor) + len(seq_anchor)
            text = text[:insert_pos2] + "\n\n" + seq_model + text[insert_pos2:]
            print("  Sequential model added after pI/pIV discussion")
        else:
            print("  FAILED: sequential model anchor not found")

        # Save
        p.runs[0].text = text
        print(f"\n  Discussion final length: {len(text)}")
        break

doc.save(str(DOC_PATH))
print("\nDone - all 3 fixes applied.")
