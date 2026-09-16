# -*- coding: utf-8 -*-
"""把补充图重编号（引用替换 + 图注块重排）同步到投稿包 Manuscript.docx（原地）。"""
import docx, re, os, shutil
from docx import Document

MS = 'D:/openclaw_workspace/figures_pub/output/Submission_Package_2026-09-14/01_Manuscript/Manuscript.docx'
BAK = 'D:/openclaw_workspace/figures_pub/output/_submission_backups_2026-09-14/Manuscript_backup_preSrenumber.docx'

OLD_TO_NEW = {1:1, 2:2, 3:3, 6:4, 10:5, 9:6, 7:7, 4:8, 13:9, 22:10,
              18:11, 11:12, 12:13, 15:14, 16:15, 19:16, 20:17, 21:18,
              5:19, 8:20, 14:21, 17:22}
PAT = re.compile(r'(Fig(?:ure|s)?\.?\s*)S(\d+)([a-z]?)')

def map_s(m):
    n = int(m.group(2)); let = m.group(3) or ''
    return m.group(1) + 'S%d%s' % (OLD_TO_NEW[n], let) if n in OLD_TO_NEW else m.group(0)

# 备份
os.makedirs(os.path.dirname(BAK), exist_ok=True)
shutil.copy2(MS, BAK)
print('已备份 ->', BAK)

doc = Document(MS)

# 1) 引用编号替换（run 级）
n_sub = 0
for p in doc.paragraphs:
    for r in p.runs:
        new_text, cnt = PAT.subn(map_s, r.text)
        if cnt:
            r.text = new_text
            n_sub += cnt
print('引用替换数:', n_sub)
assert n_sub == 78, '预期 78 处，实际 %d' % n_sub

# 2) 图注块重排
paras = doc.paragraphs
title_idx = [i for i, p in enumerate(paras) if re.match(r'^Supplementary Figure S\d+', p.text.strip())]
assert len(title_idx) == 22, '图注标题数 %d != 22' % len(title_idx)
ref_idx = next(i for i, p in enumerate(paras) if p.text.strip() == 'Reference')
assert ref_idx > title_idx[-1]
region_end = ref_idx - 1

blocks = []
for k, ti in enumerate(title_idx):
    num = int(re.match(r'Supplementary Figure S(\d+)', paras[ti].text).group(1))
    start = ti
    end = (title_idx[k+1] - 1) if k+1 < len(title_idx) else region_end
    blocks.append((num, start, end))
ordered = sorted(blocks, key=lambda b: b[0])
assert [b[0] for b in ordered] == list(range(1, 23)), '重排结果非 1..22'

region_elems = [paras[i]._p for i in range(title_idx[0], region_end + 1)]
anchor = paras[ref_idx]._p
flat = [paras[i]._p for num, s, e in ordered for i in range(s, e+1)]
for el in region_elems:
    el.getparent().remove(el)
for el in flat:
    anchor.addprevious(el)

doc.save(MS)
print('已保存 ->', MS)

# 3) 验证
d2 = Document(MS)
ps = d2.paragraphs
seq = []
for i, p in enumerate(ps):
    if i >= 200:
        break
    for m in re.finditer(r'Supplementary\s+Fig(?:ure|s)?\.?\s*S(\d+)', p.text):
        n = int(m.group(1))
        if n not in seq:
            seq.append(n)  # 记录首次
first = {}
for i, p in enumerate(ps):
    if i >= 200: break
    for m in re.finditer(r'Supplementary\s+Fig(?:ure|s)?\.?\s*S(\d+)', p.text):
        first.setdefault(int(m.group(1)), i)
order = sorted(first, key=lambda x: first[x])
print('正文首次出现顺序:', order)
print('严格递增:', order == list(range(1, 23)))
leg = [p.text.strip() for p in ps if re.match(r'^Supplementary Figure S\d+', p.text.strip())]
lseq = [int(re.match(r'Supplementary Figure S(\d+)', t).group(1)) for t in leg]
print('图注顺序:', lseq)
print('图注严格递增:', lseq == list(range(1, 23)))
print('段落数:', len(ps))
full = '\n'.join(p.text for p in ps)
print('Table S21/S22 完好:', ('Supplementary Table S21' in full) and ('Supplementary Table S22' in full))
print('LGALS1/GAS6 完好:', ('LGALS1' in full) and ('GAS6' in full))
