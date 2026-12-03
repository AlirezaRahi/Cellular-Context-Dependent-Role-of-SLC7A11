import pandas as pd
import numpy as np
from lifelines import CoxPHFitter
import os

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 1. پاکسازی داده‌ها
# تبدیل سن به عدد (ممکن است به صورت رشته باشد)
df['age'] = pd.to_numeric(df['age_at_initial_pathologic_diagnosis'], errors='coerce')

# تبدیل درجه تومور به عدد (G2=2, G3=3)
df['grade_num'] = df['neoplasm_histologic_grade'].str.extract(r'G(\d+)').astype(float)

# آماده‌سازی زمان و رویداد بقا
df['OS_months'] = df['OS.time'] / 30.44

# انتخاب ستون‌های مورد نیاز و حذف مقادیر خالی
cox_df = df[['OS_months', 'OS', 'SLC7A11', 'age', 'grade_num']].dropna()
print(f"Total samples for Cox analysis: {len(cox_df)}")

# 2. رگرسیون کاکس تک‌متغیره (فقط SLC7A11)
cph_uni = CoxPHFitter()
cph_uni.fit(cox_df[['OS_months', 'OS', 'SLC7A11']], duration_col='OS_months', event_col='OS')
print("\n--- Univariate Cox Regression (SLC7A11) ---")
cph_uni.print_summary()

# 3. رگرسیون کاکس چندمتغیره (SLC7A11 + سن + درجه)
cph_multi = CoxPHFitter()
cph_multi.fit(cox_df[['OS_months', 'OS', 'SLC7A11', 'age', 'grade_num']], duration_col='OS_months', event_col='OS')
print("\n--- Multivariate Cox Regression (SLC7A11 + Age + Grade) ---")
cph_multi.print_summary()

# ذخیره خروجی جدول برای مقاله
summary_df = cph_multi.summary
output_path = os.path.join(base_path, "Cox_Regression_Results.csv")
summary_df.to_csv(output_path)
print(f"\n✅ Cox results saved to: {output_path}")