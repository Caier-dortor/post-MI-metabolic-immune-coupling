# -*- coding: utf-8 -*-
"""Sync the iLISI manual-implementation fix into the submission package manuscript
and refresh MANIFEST.txt with accurate byte sizes + timestamp."""
import os
import shutil
import datetime
import docx
from docx import Document

PKG = 'D:/openclaw_workspace/figures_pub/output/Submission_Package_2026-09-14'
MS  = os.path.join(PKG, '01_Manuscript', 'Manuscript.docx')
MANIFEST = os.path.join(PKG, 'MANIFEST.txt')

OLD = 'calculated using the LISI metric (lisi v1.0).'
NEW = ('calculated using a manual implementation of the LISI metric '
       '(the mean inverse Simpson index of sample identity across the 30 '
       'nearest neighbors of 2,000 randomly sampled cells).')

# 1) apply fix in place to package manuscript
doc = Document(MS)
n_fixed = 0
for p in doc.paragraphs:
    if OLD in p.text:
        for r in p.runs:
            if OLD in r.text:
                r.text = r.text.replace(OLD, NEW)
                n_fixed += 1
                break
        else:
            new_full = p.text.replace(OLD, NEW)
            for r in p.runs[1:]:
                r.text = ''
            if p.runs:
                p.runs[0].text = new_full
            n_fixed += 1
assert n_fixed == 1, 'expected 1 fix in package manuscript, got %d' % n_fixed
doc.save(MS)
print('package manuscript fixed:', MS)

# verify
d2 = Document(MS)
hits = [p.text for p in d2.paragraphs if 'lisi' in p.text.lower()]
assert not any('lisi v1.0' in h for h in hits), 'lisi v1.0 still present!'
assert any('manual implementation' in h for h in hits), 'missing manual implementation!'
print('verified: lisi v1.0 removed, manual implementation present')

# 2) regenerate MANIFEST
now = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
entries = [
    ('01_Manuscript/Manuscript.docx', None),
    ('02_Main_Figures/Figure_1.tiff', None),
    ('02_Main_Figures/Figure_2.tiff', None),
    ('02_Main_Figures/Figure_3.tiff', None),
    ('02_Main_Figures/Figure_4.tiff', None),
    ('02_Main_Figures/Figure_5.tiff', None),
    ('02_Main_Figures/Figure_6.tiff', None),
    ('03_Supplementary_Figures/Supplementary_Figures_S1-S6.pdf', None),
    ('03_Supplementary_Figures/Supplementary_Figures_S7-S12.pdf', None),
    ('03_Supplementary_Figures/Supplementary_Figures_S13-S18.pdf', None),
    ('03_Supplementary_Figures/Supplementary_Figures_S19-S22.pdf', None),
    ('04_Supplementary_Tables/Supplementary_Tables.xlsx', None),
    ('05_Response_to_Reviewers/Response_to_Reviewer_1.docx', None),
    ('05_Response_to_Reviewers/Response_to_Reviewer_2.docx', None),
]

lines = []
lines.append('Frontiers in Immunology — Submission Package')
lines.append('Manuscript ID: 1962528')
lines.append('Rebuilt: %s' % now)
lines.append('')
lines.append('=' * 70)
ok = 0
for rel, _ in entries:
    path = os.path.join(PKG, rel.replace('/', os.sep))
    if os.path.isfile(path):
        sz = os.path.getsize(path)
        lines.append('OK  %10d B   %s' % (sz, rel))
        ok += 1
    else:
        lines.append('MISSING         %s' % rel)
lines.append('=' * 70)
lines.append('Total files: %d/%d' % (ok, len(entries)))
lines.append('Revision note: iLISI metric corrected to manual implementation (rev12).')

with open(MANIFEST, 'w', encoding='utf-8') as f:
    f.write('\n'.join(lines) + '\n')
print('MANIFEST regenerated:', MANIFEST)
