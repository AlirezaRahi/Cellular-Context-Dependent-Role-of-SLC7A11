import pandas as pd
import numpy as np
import os

base_path = r"C:\Alex\new_work\Dataset2"

print("Loading Data...")
# 1. بارگذاری داده‌ها
expr_df = pd.read_csv(os.path.join(base_path, "HiSeqV2.gz"), sep='\t', compression='gzip', index_col=0)
clinical_df = pd.read_csv(os.path.join(base_path, "GBMLGG_clinicalMatrix.txt"), sep='\t', index_col=0)
survival_df = pd.read_csv(os.path.join(base_path, "GBMLGG_survival.txt"), sep='\t', index_col=0)

# 2. بررسی تمام ستون‌های بالینی
print("\n--- All Clinical Columns ---")
print(clinical_df.columns.tolist()) 

# 3. هماهنگ‌سازی شناسه‌ها (Sample IDs)
print("\nFirst 3 clinical IDs:", clinical_df.index[:3].tolist())

# 4. پیدا کردن نمونه‌های مشترک
common_samples = set(expr_df.columns).intersection(set(clinical_df.index)).intersection(set(survival_df.index))
print(f"\nTotal common samples across all datasets: {len(common_samples)}")

if len(common_samples) == 0:
    print("⚠️ Warning: No common samples found! We need to fix the Sample IDs.")
else:
    # 5. فیلتر کردن و ساخت دیتاست نهایی
    # Transpose کردن دیتای بیان ژن تا سطرها بیمار و ستون‌ها ژن شوند
    expr_transposed = expr_df[list(common_samples)].T 
    
    # استخراج فقط ژن SLC7A11 و چند ژن مهم دیگر برای شروع
    genes_of_interest = ['SLC7A11', 'GPX4', 'ACSL4', 'GCLC', 'GCLM', 'SLC3A2', 'TFRC', 'AIFM2']
    # فقط ژن‌هایی را انتخاب کن که در دیتاست وجود دارند
    available_genes = [g for g in genes_of_interest if g in expr_transposed.columns]
    
    final_df = expr_transposed[available_genes].copy()
    
    # اضافه کردن اطلاعات بالینی
    final_df = final_df.join(clinical_df.loc[list(common_samples)])
    
    # ✅ اصلاح خطا: حذف ستون _PATIENT از دیتافریم بقا قبل از اتصال به دیتافریم نهایی
    if '_PATIENT' in survival_df.columns:
        survival_df = survival_df.drop(columns=['_PATIENT'])
        
    # اضافه کردن اطلاعات بقا
    final_df = final_df.join(survival_df.loc[list(common_samples)])
    
    print(f"✅ Final merged dataset shape: {final_df.shape}")
    
    # 6. ذخیره دیتاست نهایی
    output_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11\master_dataset.csv"
    final_df.to_csv(output_path)
    print(f"✅ Master dataset saved to: {output_path}")
    
    # 7. بررسی توزیع Grade و Histology (اگر در ستون‌ها باشد)
    for col in final_df.columns:
        if 'histology' in col.lower() or 'grade' in col.lower():
            print(f"\nValue counts for {col}:")
            print(final_df[col].value_counts().head())