# -*- coding: utf-8 -*-
"""按新编号重建 4 个拼版 PDF（每页一图，页序 = S1..S22），并同步投稿包。"""
import os, re
import pymupdf

BASE = 'D:/openclaw_workspace/figures_pub/output/Frontiers/supplement/'
PKG = 'D:/openclaw_workspace/figures_pub/output/Submission_Package_2026-09-14/03_Supplementary_Figures/'

def find_pdf(n):
    for f in os.listdir(BASE):
        m = re.match(r'^FigS(\d+)_.*\.pdf$', f)
        if m and int(m.group(1)) == n:
            return os.path.join(BASE, f)
    raise FileNotFoundError('FigS%d' % n)

groups = [(1, 6), (7, 12), (13, 18), (19, 22)]
for lo, hi in groups:
    out_name = 'Fig S%d-S%d.pdf' % (lo, hi)
    out = pymupdf.open()
    for n in range(lo, hi + 1):
        src = pymupdf.open(find_pdf(n))
        assert src.page_count == 1, '%s 页数 %d != 1' % (find_pdf(n), src.page_count)
        out.insert_pdf(src)
        src.close()
    tmp = BASE + '__tmp_comp.pdf'
    out.save(tmp)
    out.close()
    os.replace(tmp, BASE + out_name)
    print('重建:', out_name)

# 验证：每个拼版每页标题编号
print()
all_ok = True
for lo, hi in groups:
    name = 'Fig S%d-S%d.pdf' % (lo, hi)
    doc = pymupdf.open(BASE + name)
    seq = []
    for pno in range(doc.page_count):
        txt = doc[pno].get_text()
        m = re.search(r'Supplementary Figure S(\d+)', txt)
        seq.append(int(m.group(1)) if m else None)
    doc.close()
    expect = list(range(lo, hi + 1))
    ok = seq == expect
    all_ok = all_ok and ok
    print('%-18s 页序 %s %s' % (name, seq, 'OK' if ok else '!!! 应为 %s' % expect))

print()
print('拼版全部正确:', all_ok)

if all_ok:
    # 同步投稿包
    import shutil
    for lo, hi in groups:
        name = 'Fig S%d-S%d.pdf' % (lo, hi)
        shutil.copy2(BASE + name, PKG + name)
        a = os.path.getsize(BASE + name)
        b = os.path.getsize(PKG + name)
        print('同步 %s (%d B) %s' % (name, a, 'OK' if a == b else '!!! 字节不一致'))
    print('投稿包同步完成')
