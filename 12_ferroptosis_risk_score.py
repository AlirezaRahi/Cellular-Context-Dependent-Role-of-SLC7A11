import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
import os
from sklearn.preprocessing import StandardScaler
import pickle # ✅ اضافه کردن ماژول pickle

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 1. آماده‌سازی داده‌ها
genes = ['SLC7A11', 'GPX4', 'ACSL4', 'GCLC', 'GCLM', 'SLC3A2', 'TFRC', 'AIFM2']
df['age'] = pd.to_numeric(df['age_at_initial_pathologic_diagnosis'], errors='coerce')
df['OS_months'] = df['OS.time'] / 30.44

# جدا کردن GBM و LGG برای اطمینان از صحت
def map_tumor_type(row):
    icd = str(row.get('icd_o_3_histology', ''))
    if icd == '9440/3': return 'GBM'
    elif icd in ['9382/3', '9401/3', '9450/3', '9451/3']: return 'LGG'
    return np.nan
df['Tumor_Type'] = df.apply(map_tumor_type, axis=1)

# فیلتر کردن داده‌های مورد نیاز
risk_df = df.dropna(subset=['OS_months', 'OS'] + genes).copy()

# 2. نرمال‌سازی Z-Score برای دیتای بیان ژن
scaler = StandardScaler()
genes_scaled = scaler.fit_transform(risk_df[genes])
genes_scaled_df = pd.DataFrame(genes_scaled, columns=genes, index=risk_df.index)
risk_df[genes] = genes_scaled_df

# ✅ ذخیره کردن اسکیلر آموزش‌دیده روی TCGA برای استفاده در اعتبارسنجی خارجی
scaler_path = os.path.join(base_path, "scaler_tcga.pkl")
with open(scaler_path, 'wb') as f:
    pickle.dump(scaler, f)
print(f"✅ Scaler saved to: {scaler_path}")

# 3. آموزش مدل Cox برای استخراج ضرایب (Coefficients) و ساخت Risk Score
cph = CoxPHFitter()
cph.fit(risk_df[['OS_months', 'OS'] + genes], duration_col='OS_months', event_col='OS')

# محاسبه Risk Score
coefficients = cph.params_
print("--- Cox Coefficients for Risk Score ---")
print(coefficients)

# ✅ ذخیره ضرایب برای اینکه در کد ۱۳ به صورت دستی وارد نکنید
coefficients_path = os.path.join(base_path, "cox_coefficients.csv")
coefficients.to_csv(coefficients_path)
print(f"✅ Cox coefficients saved to: {coefficients_path}")

risk_df['Ferroptosis_Risk_Score'] = np.dot(risk_df[genes], coefficients)

# 4. تقسیم بیماران به دو گروه High Risk و Low Risk
median_risk = risk_df['Ferroptosis_Risk_Score'].median()
risk_df['Risk_Group'] = np.where(risk_df['Ferroptosis_Risk_Score'] > median_risk, 'High Risk', 'Low Risk')

# 5. رسم نمودار Kaplan-Meier
plt.figure(figsize=(10, 7))
kmf = KaplanMeierFitter()

mask_high = risk_df['Risk_Group'] == 'High Risk'
mask_low = risk_df['Risk_Group'] == 'Low Risk'

kmf.fit(risk_df['OS_months'][mask_high], event_observed=risk_df['OS'][mask_high], label='High Risk (Ferroptosis Score)')
ax = kmf.plot_survival_function(color='#d62728', linewidth=2)

kmf.fit(risk_df['OS_months'][mask_low], event_observed=risk_df['OS'][mask_low], label='Low Risk (Ferroptosis Score)')
kmf.plot_survival_function(ax=ax, color='#2ca02c', linewidth=2)

results = logrank_test(
    risk_df['OS_months'][mask_high], risk_df['OS_months'][mask_low],
    event_observed_A=risk_df['OS'][mask_high], event_observed_B=risk_df['OS'][mask_low]
)

plt.title(f'Overall Survival by Ferroptosis Risk Score\nLog-rank p-value = {results.p_value:.2e}', fontsize=15)
plt.xlabel('Time (Months)', fontsize=12)
plt.ylabel('Overall Survival Probability', fontsize=12)
plt.grid(True, linestyle='--', alpha=0.6)
plt.tight_layout()
plot_path = os.path.join(base_path, "Ferroptosis_Risk_Score_Survival.png")
plt.savefig(plot_path, dpi=300)
plt.show()

print(f"\n✅ Risk Score survival plot saved to: {plot_path}")