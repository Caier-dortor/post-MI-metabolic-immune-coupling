# -*- coding: utf-8 -*-
"""rev12 -> rev13: 补充图按正文首次出现顺序重编号（正文引用 + 图注标题）。

映射（旧 -> 新）按正文首次出现顺序：
  1,2,3 不变；6->4, 10->5, 9->6, 7->7, 4->8, 13->9, 22->10, 18->11,
  11->12, 12->13, 15->14, 16->15, 19->16, 20->17, 21->18,
  5->19, 8->20, 14->21, 17->22

安全约束：只在 "Fig/Figure/Figs" 前缀后替换 S 编号，绝不碰
Supplementary Table、LGALS1/3/6/9、GAS7 等。
"""
import docx, re, sys
from docx import Document

SRC = 'D:/openclaw_workspace/figures_pub/output/Frontiers/manuscript_rev12.docx'
DST = 'D:/openclaw_workspace/figures_pub/output/Frontiers/manuscript_rev13.docx'

OLD_TO_NEW = {1:1, 2:2, 3:3, 6:4, 10:5, 9:6, 7:7, 4:8, 13:9, 22:10,
              18:11, 11:12, 12:13, 15:14, 16:15, 19:16, 20:17, 21:18,
              5:19, 8:20, 14:21, 17:22}

# 只匹配 Fig/Figure/Figs 后面的 S 编号（图注标题用 Figure，正文用 Fig./Figs.）
PAT = re.compile(r'(Fig(?:ure|s)?\.?\s*)S(\d+)([a-z]?)')

def map_s(m):
    n = int(m.group(2))
    let = m.group(3) or ''
    if n in OLD_TO_NEW:
        return m.group(1) + 'S%d%s' % (OLD_TO_NEW[n], let)
    return m.group(0)

DRY = '--apply' not in sys.argv

doc = Document(SRC)
changes = []
for i, p in enumerate(doc.paragraphs):
    for j, r in enumerate(p.runs):
        new_text, cnt = PAT.subn(map_s, r.text)
        if cnt:
            # 记录每个具体改动
            for m in PAT.finditer(r.text):
                n = int(m.group(2))
                if n in OLD_TO_NEW:
                    changes.append((i, 'S%d%s' % (n, m.group(3) or ''),
                                    'S%d%s' % (OLD_TO_NEW[n], m.group(3) or '')))
            if not DRY:
                r.text = new_text

print('总替换数:', len(changes))
# 按段落汇总打印
from collections import defaultdict
agg = defaultdict(list)
for i, old, new in changes:
    agg[i].append('%s->%s' % (old, new))
for i in sorted(agg):
    print('para %-3d | %s' % (i, ', '.join(agg[i])))

if DRY:
    print('\n[dry-run] 未写入文件。确认无误后加 --apply 重跑。')
else:
    doc.save(DST)
    print('\n已保存 ->', DST)
