# -*- coding: utf-8 -*-
"""rev13: 重排补充图图注块，让物理顺序 = 新编号 S1->S22。

图注区域 = para 205..259（'Supplementary Figures' 标题之后，'Reference' 之前）。
每个图注块 = 'Supplementary Figure Sx |' 标题段 + 后续描述段，到下一标题段前。
按标题段里已改好的新编号排序，移动整个 <w:p> 元素（保留 run 格式）。
"""
import docx, re, sys
from docx import Document

SRC = 'D:/openclaw_workspace/figures_pub/output/Frontiers/manuscript_rev13.docx'
DST = 'D:/openclaw_workspace/figures_pub/output/Frontiers/manuscript_rev13.docx'

DRY = '--apply' not in sys.argv

doc = Document(SRC)
paras = doc.paragraphs

# 1) 定位图注区域边界
title_idx = []
for i, p in enumerate(paras):
    if re.match(r'^Supplementary Figure S\d+', p.text.strip()):
        title_idx.append(i)
assert len(title_idx) == 22, '预期 22 个图注标题，实际 %d' % len(title_idx)

region_start = title_idx[0]
# 找 'Reference' 标题作为图注区域结束锚点
ref_idx = None
for i, p in enumerate(paras):
    if p.text.strip() == 'Reference':
        ref_idx = i
        break
assert ref_idx is not None and ref_idx > title_idx[-1], '未找到 Reference 锚点'
region_end = ref_idx - 1  # 最后一个图注描述段

# 2) 划分块（按标题段）
blocks = []  # (新编号, start, end)
for k, ti in enumerate(title_idx):
    new_num = int(re.match(r'Supplementary Figure S(\d+)', paras[ti].text).group(1))
    start = ti
    end = (title_idx[k + 1] - 1) if k + 1 < len(title_idx) else region_end
    blocks.append((new_num, start, end))

print('当前物理顺序（新编号）:', [b[0] for b in blocks])

# 3) 按新编号排序
ordered = sorted(blocks, key=lambda b: b[0])
new_seq = [b[0] for b in ordered]
print('重排后顺序:', new_seq)
assert new_seq == list(range(1, 23)), '重排结果非 1..22 递增！'

if DRY:
    print('\n[dry-run] 未写入。加 --apply 执行。')
    sys.exit(0)

# 4) 执行 XML 重排
# 收集图注区域段落元素
region_elems = [paras[i]._p for i in range(region_start, region_end + 1)]
anchor = paras[ref_idx]._p  # Reference 标题元素，作为插入锚点

# 按新顺序展开段落元素
new_order_flat = []
for new_num, start, end in ordered:
    for i in range(start, end + 1):
        new_order_flat.append(paras[i]._p)

# 从 body 移除图注区域所有段落
for el in region_elems:
    el.getparent().remove(el)

# 按新顺序插回（在 anchor 之前）
for el in new_order_flat:
    anchor.addprevious(el)

doc.save(DST)
print('\n已保存 ->', DST)
