import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import zipfile
import io

base_path = r"C:\Alex\new_work\Dataset4"
sc_path = os.path.join(base_path, "CGGA.scRNAseq_6148.count.matrix.tsv.zip")

print("Loading single-cell data...")

# 1. خواندن از زیپ
with zipfile.ZipFile(sc_path, 'r') as z:
    target_file = [f for f in z.namelist() if not f.startswith('__MACOSX')][0]
    print(f"Reading {target_file}...")
    with z.open(target_file) as f:
        text_stream = io.TextIOWrapper(f, encoding='utf-8')
        adata = sc.read_csv(text_stream, delimiter='\t').T

print("Creating AnnData object and filtering...")
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata.var_names_make_unique()

# 3. نرمال‌سازی
if adata.X.max() > 50:
    print("Normalizing data...")
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

# ذخیره بیان ژن قبل از فیلتر
if 'SLC7A11' in adata.var_names:
    adata.obs['SLC7A11_Expression'] = adata[:, 'SLC7A11'].X.toarray().flatten()
else:
    print("❌ SLC7A11 not found!")
    exit()

print("Computing PCA and UMAP (this may take a minute)...")
adata_hvg = adata.copy()
sc.pp.highly_variable_genes(adata_hvg, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata_hvg = adata_hvg[:, adata_hvg.var.highly_variable]
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, svd_solver='arpack')
sc.pp.neighbors(adata_hvg, n_neighbors=10, n_pcs=40)
sc.tl.umap(adata_hvg)

# انتقال مختصات UMAP
adata.obsm['X_umap'] = adata_hvg.obsm['X_umap']

# ==========================================
# 🚀 رسم نمودار با Matplotlib (برای جلوگیری از خالی شدن)
# ==========================================
print("Plotting SLC7A11 expression on UMAP...")

# استخراج مختصات UMAP و مقادیر بیان ژن
umap_coords = adata.obsm['X_umap']
expression = adata.obs['SLC7A11_Expression'].values

plt.figure(figsize=(10, 8))
# رسم نقاط (هر نقطه یک سلول است، رنگ آن بر اساس بیان SLC7A11 است)
scatter = plt.scatter(umap_coords[:, 0], umap_coords[:, 1], 
                      c=expression, cmap='Reds', s=15, alpha=0.8, edgecolors='none')

plt.colorbar(scatter, label='SLC7A11 Expression (Log-Normalized)')
plt.title("SLC7A11 Expression in CGGA Single Cells (UMAP)", fontsize=16)
plt.xlabel("UMAP 1", fontsize=12)
plt.ylabel("UMAP 2", fontsize=12)
plt.tight_layout()

output_dir = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
plot_path = os.path.join(output_dir, "SingleCell_UMAP_SLC7A11_Final.png")
plt.savefig(plot_path, dpi=300)
plt.show()

print(f"✅ UMAP plot saved successfully to: {plot_path}")