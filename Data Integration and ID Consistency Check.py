import pandas as pd
import os

# ۱. تنظیم مسیر پایه (مسیر دیتاست شما)
base_path = r"C:\Alex\new_work\Dataset2"

# 2. بارگذاری اطلاعات بالینی
print("Loading Clinical Data...")
# ⚠️ نکته مهم: اگر فایل شما پسوند .txt دارد، حتماً بنویسید "GBMLGG_clinicalMatrix.txt"
clinical_path = os.path.join(base_path, "GBMLGG_clinicalMatrix.txt") 
clinical_df = pd.read_csv(clinical_path, sep='\t', index_col=0)
print(f"✅ Clinical Matrix Shape: {clinical_df.shape}")

# 3. بارگذاری اطلاعات بقا
print("\nLoading Survival Data...")
survival_path = os.path.join(base_path, "GBMLGG_survival.txt")
survival_df = pd.read_csv(survival_path, sep='\t', index_col=0)
print(f"✅ Survival Data Shape: {survival_df.shape}")

# 4. بررسی ستون‌های کلیدی در اطلاعات بالینی
# ما دنبال ستون‌های IDH، MGMT، Grade و Type هستیم
print("\nClinical columns of interest:")
cols_of_interest = [col for col in clinical_df.columns if any(keyword in col.upper() for keyword in ['IDH', 'MGMT', 'GRADE', 'HISTOLOGY', 'AGE'])]
print(cols_of_interest)

# 5. بررسی اطلاعات بقا
print("\nSurvival columns:")
print(survival_df.columns.tolist())