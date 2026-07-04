"""Download SCENIC cisTarget databases for mouse (mm10)."""
import urllib.request
import os

OUT_DIR = "D:/openclaw_workspace/figures_pub/output/SCENIC/db"
os.makedirs(OUT_DIR, exist_ok=True)

BASE = "https://resources.aertslab.org/cistarget"

# 1. Motif annotations (small, ~5MB)
motif_file = os.path.join(OUT_DIR, "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl")
if not os.path.exists(motif_file):
    url = f"{BASE}/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"
    print(f"Downloading motif annotations...")
    urllib.request.urlretrieve(url, motif_file)
    print(f"  Saved: {motif_file}")
else:
    print(f"Motif file exists: {motif_file}")

# 2. Ranking database for mm10 (~1.2GB)
rank_file = os.path.join(OUT_DIR, "mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather")
if not os.path.exists(rank_file):
    url = f"{BASE}/databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
    print(f"Downloading ranking database (~1.2GB, this will take a while)...")
    urllib.request.urlretrieve(url, rank_file)
    print(f"  Saved: {rank_file}")
else:
    print(f"Ranking file exists: {rank_file}")

# 3. TF list for mouse
tf_file = os.path.join(OUT_DIR, "mm_mgi_tfs.txt")
if not os.path.exists(tf_file):
    url = f"{BASE}/allTFs/mgi_tfs.txt"
    print(f"Downloading TF list...")
    urllib.request.urlretrieve(url, tf_file)
    print(f"  Saved: {tf_file}")
else:
    print(f"TF list exists: {tf_file}")

print("\nAll SCENIC databases ready!")
for f in [motif_file, rank_file, tf_file]:
    size_mb = os.path.getsize(f) / 1024 / 1024
    print(f"  {os.path.basename(f)}: {size_mb:.1f} MB")
