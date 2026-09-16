# -*- coding: utf-8 -*-
"""清理投稿包 03 目录新旧拼版错位：
1. 投稿包里旧内容的 Supplementary_Figures_*.pdf 备份后删除
2. 新内容的 Fig Sx-Sy.pdf 重命名为 Supplementary_Figures_Sx-Sy.pdf（投稿包 + supplement 源目录）
3. 清理 supplement 目录两个 .png.rgba.bak 残留（移入备份目录）
4. 重生成 MANIFEST（rev13 重编号说明）
"""
import os, re, shutil, datetime
import pymupdf

BASE = 'D:/openclaw_workspace/figures_pub/output/Frontiers/supplement/'
PKG  = 'D:/openclaw_workspace/figures_pub/output/Submission_Package_2026-09-14/'
PKG3 = PKG + '03_Supplementary_Figures/'
BACKUP = 'D:/openclaw_workspace/figures_pub/output/_submission_backups_2026-09-14/'
os.makedirs(BACKUP, exist_ok=True)

GROUPS = [(1,6),(7,12),(13,18),(19,22)]

# --- 1) 验证 "Fig Sx-Sy.pdf"（新内容）页序正确 ---
print('=== 验证新内容拼版页序 ===')
all_ok = True
for lo, hi in GROUPS:
    name = 'Fig S%d-S%d.pdf' % (lo, hi)
    doc = pymupdf.open(PKG3 + name)
    seq = []
    for pno in range(doc.page_count):
        m = re.search(r'Supplementary Figure S(\d+)', doc[pno].get_text())
        seq.append(int(m.group(1)) if m else None)
    doc.close()
    ok = seq == list(range(lo, hi+1))
    all_ok = all_ok and ok
    print('%-20s %s %s' % (name, seq, 'OK' if ok else '!!!'))
assert all_ok, '新内容拼版页序验证失败，中止'
print('页序全部正确\n')

# --- 2) 备份并删除旧内容 Supplementary_Figures_*.pdf ---
print('=== 备份并删除旧内容拼版 ===')
for lo, hi in GROUPS:
    name = 'Supplementary_Figures_S%d-S%d.pdf' % (lo, hi)
    src = PKG3 + name
    shutil.copy2(src, BACKUP + name + '.pre_renumber_content')
    os.remove(src)
    print('已备份+删除:', name)

# --- 3) 重命名新内容拼版为规范名（投稿包 + 源目录） ---
print()
print('=== 重命名新内容拼版 ===')
for lo, hi in GROUPS:
    old = 'Fig S%d-S%d.pdf' % (lo, hi)
    new = 'Supplementary_Figures_S%d-S%d.pdf' % (lo, hi)
    os.replace(PKG3 + old, PKG3 + new)
    if os.path.exists(BASE + old):
        os.replace(BASE + old, BASE + new)
    print('%s -> %s' % (old, new))

# --- 4) 清理 .rgba.bak 残留 ---
print()
print('=== 清理 .rgba.bak ===')
for f in os.listdir(BASE):
    if f.endswith('.rgba.bak'):
        shutil.copy2(BASE + f, BACKUP + f)
        os.remove(BASE + f)
        print('已移除:', f)

# --- 5) 验证投稿包 03 目录最终状态 ---
print()
print('=== 投稿包 03 最终状态 ===')
final = sorted(os.listdir(PKG3))
assert len(final) == 4, '应有 4 个文件，实际 %d: %s' % (len(final), final)
for f in final:
    doc = pymupdf.open(PKG3 + f)
    first = re.search(r'Supplementary Figure S(\d+)', doc[0].get_text())
    n = doc.page_count
    doc.close()
    print('%-42s %d页 | 首页 S%s | %d B' % (f, n, first.group(1) if first else '?', os.path.getsize(PKG3 + f)))

# --- 6) 重生成 MANIFEST ---
print()
rows = []
for root, dirs, files in os.walk(PKG):
    # 跳过备份等隐藏目录（投稿包内无）
    for f in sorted(files):
        full = os.path.join(root, f)
        rel = os.path.relpath(full, PKG).replace(os.sep, '/')
        if rel == 'MANIFEST.txt' or rel.startswith('code_release_2026-09-15' + '/'):
            continue
        rows.append((rel, os.path.getsize(full)))
rows.sort(key=lambda x: x[0])
zip_size = os.path.getsize(PKG + 'code_release_2026-09-15.zip')

lines = []
lines.append('Frontiers in Immunology — Submission Package')
lines.append('Manuscript ID: 1962528')
lines.append('Rebuilt: %s' % datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S'))
lines.append('')
lines.append('=' * 70)
for rel, size in rows:
    lines.append('OK  %10d B   %s' % (size, rel))
lines.append('OK  %10d B   code_release_2026-09-15.zip (code release, 49 files)' % zip_size)
lines.append('=' * 70)
lines.append('Total files: %d/%d' % (len(rows)+1, len(rows)+1))
lines.append('Revision note: Supplementary figures renumbered by order of first citation in main text (rev13); figure legends and PNG titles updated accordingly.')
open(PKG + 'MANIFEST.txt', 'w', encoding='utf-8').write('\n'.join(lines) + '\n')
print('MANIFEST 已重生成，共 %d 文件' % (len(rows)+1))
