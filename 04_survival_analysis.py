import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
import os

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 1. آماده‌سازی داده‌های بقا
# حذف نمونه‌هایی که اطلاعات بقا یا بیان ژن ندارند
df_surv = df.dropna(subset=['SLC7A11', 'OS', 'OS.time']).copy()

# محاسبه زمان بقا بر حسب ماه (OS.time در Xena معمولاً بر حسب روز است)
df_surv['OS_months'] = df_surv['OS.time'] / 30.44 

# 2. تقسیم بیماران به دو گروه High و Low بر اساس میانه (Median) بیان ژن
median_expr = df_surv['SLC7A11'].median()
df_surv['Expression_Group'] = np.where(df_surv['SLC7A11'] > median_expr, 'High', 'Low')

print(f"Median SLC7A11 Expression: {median_expr:.2f}")
print("Group sizes:\n", df_surv['Expression_Group'].value_counts())

# 3. رسم نمودار Kaplan-Meier
plt.figure(figsize=(10, 7))
kmf = KaplanMeierFitter()

# گروه High
mask_high = df_surv['Expression_Group'] == 'High'
kmf.fit(df_surv['OS_months'][mask_high], event_observed=df_surv['OS'][mask_high], label='High SLC7A11')
ax = kmf.plot_survival_function(color='#ff7f0e', linewidth=2)

# گروه Low
mask_low = df_surv['Expression_Group'] == 'Low'
kmf.fit(df_surv['OS_months'][mask_low], event_observed=df_surv['OS'][mask_low], label='Low SLC7A11')
kmf.plot_survival_function(ax=ax, color='#1f77b4', linewidth=2)

# محاسبه Log-rank test
results = logrank_test(
    df_surv['OS_months'][mask_high], df_surv['OS_months'][mask_low],
    event_observed_A=df_surv['OS'][mask_high], event_observed_B=df_surv['OS'][mask_low]
)
p_value = results.p_value

plt.title(f'Overall Survival by SLC7A11 Expression (All Glioma)\nLog-rank p-value = {p_value:.2e}', fontsize=15)
plt.xlabel('Time (Months)', fontsize=12)
plt.ylabel('Overall Survival Probability', fontsize=12)
plt.grid(True, linestyle='--', alpha=0.6)
plt.ylim(0, 1.05)

# ذخیره نمودار
plot_path = os.path.join(base_path, "KaplanMeier_SLC7A11.png")
plt.savefig(plot_path, dpi=300)
print(f"\n✅ Survival plot saved to: {plot_path}")
plt.show()