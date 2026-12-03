import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import mannwhitneyu
import os

# 1. بارگذاری دیتاست نهایی
base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 2. پاکسازی داده‌های بالینی
# الف) تفکیک GBM و LGG بر اساس کدهای ICD-O-3 و ستون _primary_disease
def map_tumor_type(row):
    # روش اول: استفاده از کد ICD
    icd = str(row.get('icd_o_3_histology', ''))
    if icd == '9440/3':
        return 'GBM'
    elif icd in ['9382/3', '9401/3', '9450/3', '9451/3']:
        return 'LGG'
    
    # روش دوم (پشتیبان): استفاده از نام بیماری
    disease = str(row.get('_primary_disease', '')).lower()
    if 'glioblastoma' in disease:
        return 'GBM'
    elif 'lower grade glioma' in disease or 'astrocytoma' in disease or 'oligodendroglioma' in disease:
        return 'LGG'
    return np.nan

df['Tumor_Type'] = df.apply(map_tumor_type, axis=1)

# ب) پاکسازی وضعیت IDH
def map_idh_status(val):
    if pd.isna(val): return np.nan
    val = str(val).upper()
    if 'YES' in val or 'MUT' in val or 'POS' in val:
        return 'IDH-Mutant'
    elif 'NO' in val or 'WT' in val or 'WILD' in val or 'NEG' in val:
        return 'IDH-Wildtype'
    return np.nan

df['IDH_Status'] = df['ldh1_mutation_found'].apply(map_idh_status)

# بررسی توزیع جدید داده‌ها (باید اعداد منطقی باشند)
print("Tumor Type Distribution:\n", df['Tumor_Type'].value_counts(dropna=False))
print("\nIDH Status Distribution:\n", df['IDH_Status'].value_counts(dropna=False))

# 3. رسم نمودارها
fig, axes = plt.subplots(1, 2, figsize=(14, 6))
sns.set_theme(style="whitegrid")

# --- نمودار اول: SLC7A11 در GBM vs LGG ---
df_type = df.dropna(subset=['Tumor_Type', 'SLC7A11'])

gbm_expr = df_type[df_type['Tumor_Type'] == 'GBM']['SLC7A11']
lgg_expr = df_type[df_type['Tumor_Type'] == 'LGG']['SLC7A11']
stat, p_val_type = mannwhitneyu(gbm_expr, lgg_expr, alternative='two-sided')

# استفاده از hue برای رفع Warning
sns.violinplot(x='Tumor_Type', y='SLC7A11', data=df_type, hue='Tumor_Type',
               order=['LGG', 'GBM'], palette=['#66b3ff', '#ff9999'], ax=axes[0], inner="box", legend=False)
axes[0].set_title(f'SLC7A11 Expression: LGG vs GBM\n(p-value = {p_val_type:.2e})', fontsize=14)
axes[0].set_ylabel('SLC7A11 Expression (Log2)', fontsize=12)
axes[0].set_xlabel('')

# --- نمودار دوم: SLC7A11 در IDH-Mutant vs IDH-Wildtype ---
df_idh = df.dropna(subset=['IDH_Status', 'SLC7A11'])

mut_expr = df_idh[df_idh['IDH_Status'] == 'IDH-Mutant']['SLC7A11']
wt_expr = df_idh[df_idh['IDH_Status'] == 'IDH-Wildtype']['SLC7A11']
stat, p_val_idh = mannwhitneyu(mut_expr, wt_expr, alternative='two-sided')

sns.violinplot(x='IDH_Status', y='SLC7A11', data=df_idh, hue='IDH_Status',
               order=['IDH-Mutant', 'IDH-Wildtype'], palette=['#99ff99', '#ffcc99'], ax=axes[1], inner="box", legend=False)
axes[1].set_title(f'SLC7A11 Expression by IDH Status\n(p-value = {p_val_idh:.2e})', fontsize=14)
axes[1].set_ylabel('')
axes[1].set_xlabel('')

plt.tight_layout()
plot_path = os.path.join(base_path, "SLC7A11_Expression_ViolinPlots_Fixed.png")
plt.savefig(plot_path, dpi=300)
print(f"\n✅ New plots saved to: {plot_path}")
plt.show()