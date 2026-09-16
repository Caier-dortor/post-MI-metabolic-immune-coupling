"""Extract the 15 scRNA-seq samples from GSE214611_RAW.tar for R Seurat re-analysis.
Excludes Visium (V) and single-nucleus (sn*hr) samples.
Each inner tar.gz -> extracted/<GSM>/ (10x matrix.mtx.gz + features/genes + barcodes).
"""
import sys, tarfile, shutil
from pathlib import Path

BASE = Path("D:/openclaw_workspace/figures_pub")
TAR = BASE / "data" / "GSE214611_RAW.tar"
OUT = BASE / "data" / "GSE214611" / "extracted"
OUT.mkdir(parents=True, exist_ok=True)

KEEP = {'snd0', 'snd1', 'snd3', 'snd7'}  # scRNA-seq only

with tarfile.open(TAR, 'r') as tar:
    members = tar.getmembers()
    inner_tars = []
    for m in members:
        name = m.name.split('/')[-1]
        if not name.endswith('.tar.gz'):
            continue
        parts = name.replace('.tar.gz', '').split('_')
        if len(parts) < 2:
            continue
        if parts[1] in KEEP:
            inner_tars.append(m)

    print(f"scRNA-seq inner tars to extract: {len(inner_tars)}")

    for i, m in enumerate(inner_tars, 1):
        gsm = m.name.split('/')[-1].replace('.tar.gz', '')
        dest = OUT / gsm
        dest.mkdir(parents=True, exist_ok=True)
        print(f"[{i}/{len(inner_tars)}] {gsm} ...", flush=True)
        try:
            # extract outer member to temp, then inner to dest
            tar.extract(m, OUT)
            inner_path = OUT / m.name.split('/')[-1]
            with tarfile.open(inner_path, 'r') as inner:
                inner.extractall(dest)
            inner_path.unlink()  # remove the inner tar after extraction
            # list what we got
            files = sorted(p.name for p in dest.rglob('*') if p.is_file())
            mtx = [f for f in files if 'matrix' in f]
            feat = [f for f in files if 'feature' in f or 'gene' in f]
            print(f"    -> {len(files)} files, matrix={bool(mtx)}, features/genes={bool(feat)}")
        except Exception as e:
            print(f"    ERROR: {e}")

print("\nDone. Extracted to:", OUT)
