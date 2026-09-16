# -*- coding: utf-8 -*-
"""从已改标题的单图 PDF 重新渲染 300 DPI PNG，替换图像内标题仍为旧编号的 PNG。

背景：renumber_supp_files.py 对 PNG 只做了文件名重命名（shutil.move），
图像内标题文字仍是旧编号。此处从对应 PDF（标题已是新编号）重新渲染 RGB PNG。
"""
import os, re, shutil, tempfile
import pymupdf

BASE = 'D:/openclaw_workspace/figures_pub/output/Frontiers/supplement/'
BACKUP = 'D:/openclaw_workspace/figures_pub/output/_supp_backup_renumber_2026-09-15/'

# 编号变化的图（存在 PNG 的 9 张）
NEED = ['FigS4_phago_receptors_by_condition',
        'FigS5_MHC2_violin',
        'FigS8_MDS',
        'FigS10_mxi1_regulatory_hierarchy',
        'FigS11_ifng_axis_validation',
        'FigS16_cross_study_validation',
        'FigS17_sensitivity_analysis',
        'FigS19_CM_carriage',
        'FigS20_per_sample_distributions']

os.makedirs(BACKUP, exist_ok=True)

for name in NEED:
    png = os.path.join(BASE, name + '.png')
    pdf = os.path.join(BASE, name + '.pdf')
    if not os.path.exists(png):
        print('SKIP (no png):', name)
        continue
    if not os.path.exists(pdf):
        print('SKIP (no pdf):', name)
        continue

    # 1) 备份当前 PNG（旧标题 + 新文件名）
    bak = os.path.join(BACKUP, name + '.png.pre_relabel')
    shutil.copy2(png, bak)

    # 2) 从 PDF 渲染 300 DPI RGB
    doc = pymupdf.open(pdf)
    page = doc[0]
    pix = page.get_pixmap(dpi=300, alpha=False)
    doc.close()

    # 3) 原子写回（临时文件放同盘，避免跨盘 os.replace 失败）
    tmp = tempfile.NamedTemporaryFile(suffix='.png', dir=BASE, delete=False)
    tmp.close()
    pix.save(tmp.name)
    os.replace(tmp.name, png)

    print('%-40s rendered %d x %d  (dpi=300)' % (name, pix.width, pix.height))

print()
print('备份目录:', BACKUP)
print('完成 %d 张 PNG 重新渲染' % len(NEED))
