# -*- coding: utf-8 -*-
"""rev11 -> rev12: correct iLISI statement from 'lisi v1.0' package to manual implementation.

Context: the actual Fig1_QC_180mm.R computes iLISI as a manual approximation
(mean inverse Simpson index of sample identity across each cell's 30 nearest
neighbours in the integrated PCA, averaged over 2,000 randomly sampled cells),
NOT via the `lisi` R package. The manuscript wrongly claimed "(lisi v1.0)".
"""
import docx
from docx import Document

SRC = 'D:/openclaw_workspace/figures_pub/output/Frontiers/manuscript_rev11.docx'
DST = 'D:/openclaw_workspace/figures_pub/output/Frontiers/manuscript_rev12.docx'

OLD = 'calculated using the LISI metric (lisi v1.0).'
NEW = ('calculated using a manual implementation of the LISI metric '
       '(the mean inverse Simpson index of sample identity across the 30 '
       'nearest neighbors of 2,000 randomly sampled cells).')

doc = Document(SRC)
n_fixed = 0
for p in doc.paragraphs:
    if OLD in p.text:
        # paragraph is a single run (verified); replace within the run
        for r in p.runs:
            if OLD in r.text:
                r.text = r.text.replace(OLD, NEW)
                n_fixed += 1
                break
        else:
            # fallback: text split across runs -> rebuild into first run
            new_full = p.text.replace(OLD, NEW)
            for r in p.runs[1:]:
                r.text = ''
            if p.runs:
                p.runs[0].text = new_full
            n_fixed += 1

assert n_fixed == 1, 'expected exactly 1 replacement, got %d' % n_fixed
doc.save(DST)

# verify
d2 = Document(DST)
hits = [p.text for p in d2.paragraphs if 'lisi' in p.text.lower()]
for h in hits:
    print('VERIFY:', h)
assert not any('lisi v1.0' in h for h in hits), 'lisi v1.0 still present!'
assert any('manual implementation' in h for h in hits), 'manual implementation missing!'
print('OK -> saved', DST)
