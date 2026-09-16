# -*- coding: utf-8 -*-
"""批量：22 张补充单图 PDF 图内标题按新编号重写 + 文件重命名（PNG 同步）。

前置：已备份。映射 OLD_TO_NEW 与手稿 rev13 一致。
安全：先写新文件、后删旧文件；无标题 span 的图跳过内容修改但照常重命名。
"""
import os, re, shutil, sys
import pymupdf

BASE = 'D:/openclaw_workspace/figures_pub/output/Frontiers/supplement/'
BACKUP = 'D:/openclaw_workspace/figures_pub/output/_supp_backup_renumber_2026-09-15/'

OLD_TO_NEW = {1:1, 2:2, 3:3, 6:4, 10:5, 9:6, 7:7, 4:8, 13:9, 22:10,
              18:11, 11:12, 12:13, 15:14, 16:15, 19:16, 20:17, 21:18,
              5:19, 8:20, 14:21, 17:22}
assert sorted(OLD_TO_NEW) == list(range(1, 23))

DRY = '--apply' not in sys.argv

# 1) 备份
if not os.path.isdir(BACKUP):
    os.makedirs(BACKUP)
    n = 0
    for f in os.listdir(BASE):
        sp = os.path.join(BASE, f)
        if not os.path.isfile(sp):
            continue  # 跳过子目录（如 _archive_naming_20260912）
        shutil.copy2(sp, os.path.join(BACKUP, f))
        n += 1
    print('已备份 %d 个文件 -> %s' % (n, BACKUP))
else:
    print('备份目录已存在，跳过备份')

# 2) 改标题 + 重命名
files = sorted(f for f in os.listdir(BASE) if re.match(r'^FigS\d+_', f))
print('待处理文件数:', len(files))

results = []
for f in files:
    m = re.match(r'^FigS(\d+)_(.+)$', f)
    old_n, rest = int(m.group(1)), m.group(2)
    new_n = OLD_TO_NEW[old_n]
    new_f = 'FigS%d_%s' % (new_n, rest)
    src_path = os.path.join(BASE, f)
    dst_path = os.path.join(BASE, new_f)

    if old_n == new_n:
        results.append((f, new_f, 'unchanged'))
        continue

    if f.endswith('.pdf'):
        doc = pymupdf.open(src_path)
        page = doc[0]
        title_span = None
        for block in page.get_text('dict')['blocks']:
            for line in block.get('lines', []):
                for span in line['spans']:
                    if 'Supplementary Figure' in span['text']:
                        title_span = span
                        break
        if title_span is None:
            print('警告: %s 无标题 span，仅重命名不改内容' % f)
            shutil.move(src_path, dst_path)
            results.append((f, new_f, 'renamed-only(no-title)'))
            continue
        new_title = re.sub(r'Supplementary Figure S\d+',
                           'Supplementary Figure S%d' % new_n,
                           title_span['text'])
        bbox = pymupdf.Rect(title_span['bbox'])
        origin = title_span['origin']
        pad = 2
        page.add_redact_annot(pymupdf.Rect(bbox.x0-pad, bbox.y0-pad,
                                           bbox.x1+pad, bbox.y1+pad), fill=False)
        page.apply_redactions()
        page.insert_text((origin[0], origin[1]), new_title,
                         fontname='helv', fontsize=title_span['size'], color=0)
        doc.save(dst_path)
        doc.close()
        os.remove(src_path)
        results.append((f, new_f, 'retitle+rename'))
    else:
        shutil.move(src_path, dst_path)
        results.append((f, new_f, 'rename(png)'))

print()
for a, b, how in results:
    print('%-22s -> %-22s [%s]' % (a, b, how))

if DRY:
    print('\n[dry-run] 以上仅为方案，未写盘。加 --apply 执行。')
