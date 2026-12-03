import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
import os

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 1. تفکیک تومورها (مثل مرحله قبل)
def map_tumor_type(row):
    icd = str(row.get('icd_o_3_histology', ''))
    if icd == '9440/3': return 'GBM'
    elif icd in ['9382/3', '9401/3', '9450/3', '9451/3']: return 'LGG'
    disease = str(row.get('_primary_disease', '')).lower()
    if 'glioblastoma' in disease: return 'GBM'
    elif 'lower grade glioma' in disease or 'astrocytoma' in disease or 'oligodendroglioma' in disease: return 'LGG'
    return np.nan

df['Tumor_Type'] = df.apply(map_tumor_type, axis=1)

# 2. آماده‌سازی داده‌های بقا
df_surv = df.dropna(subset=['SLC7A11', 'OS', 'OS.time', 'Tumor_Type']).copy()
df_surv['OS_months'] = df_surv['OS.time'] / 30.44 
median_expr = df_surv['SLC7A11'].median()
df_surv['Expression_Group'] = np.where(df_surv['SLC7A11'] > median_expr, 'High', 'Low')

# 3. رسم نمودار برای LGG و GBM به صورت جداگانه
fig, axes = plt.subplots(1, 2, figsize=(16, 7))

for i, tumor in enumerate(['LGG', 'GBM']):
    subset = df_surv[df_surv['Tumor_Type'] == tumor]
    mask_high = subset['Expression_Group'] == 'High'
    mask_low = subset['Expression_Group'] == 'Low'
    
    kmf_high = KaplanMeierFitter()
    kmf_low = KaplanMeierFitter()
    
    kmf_high.fit(subset['OS_months'][mask_high], event_observed=subset['OS'][mask_high], label='High SLC7A11')
    kmf_low.fit(subset['OS_months'][mask_low], event_observed=subset['OS'][mask_low], label='Low SLC7A11')
    
    kmf_high.plot_survival_function(ax=axes[i], color='#ff7f0e', linewidth=2)
    kmf_low.plot_survival_function(ax=axes[i], color='#1f77b4', linewidth=2)
    
    results = logrank_test(
        subset['OS_months'][mask_high], subset['OS_months'][mask_low],
        event_observed_A=subset['OS'][mask_high], event_observed_B=subset['OS'][mask_low]
    )
    
    axes[i].set_title(f'{tumor} - Overall Survival (n={len(subset)})\nLog-rank p-value = {results.p_value:.3f}', fontsize=14)
    axes[i].set_xlabel('Time (Months)', fontsize=12)
    axes[i].set_ylabel('Survival Probability', fontsize=12)
    axes[i].grid(True, linestyle='--', alpha=0.6)

plt.tight_layout()
plot_path = os.path.join(base_path, "KaplanMeier_Stratified.png")
plt.savefig(plot_path, dpi=300)
print(f"✅ Stratified plots saved to: {plot_path}")
plt.show()