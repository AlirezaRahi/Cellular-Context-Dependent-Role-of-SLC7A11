import pandas as pd
import numpy as np
import os

# تنظیم مسیر پایه
base_path = r"C:\Alex\new_work\Dataset2"

# 1. بارگذاری ماتریس بیان ژن (RNA-seq)
print("Loading RNA-seq data...")
expr_path = os.path.join(base_path, "HiSeqV2.gz")
# این فایل معمولاً با تب (tab) جدا شده است
expr_df = pd.read_csv(expr_path, sep='\t', compression='gzip', index_col=0)

print(f"Expression Matrix Shape: {expr_df.shape}")
# خروجی به شما می‌گوید چند ژن و چند نمونه داریم

# 2. بررسی وجود ژن SLC7A11
if 'SLC7A11' in expr_df.index:
    print("✅ SLC7A11 found in the dataset.")
    slc7a11_expression = expr_df.loc['SLC7A11']
    print(f"SLC7A11 expression stats: \n{slc7a11_expression.describe()}")
else:
    print("❌ SLC7A11 NOT found. Check gene naming (e.g., SLC7A11, xCT).")

# نکته: اگر اسم ستون‌ها (نمونه‌ها) طولانی بود، ممکن است نیاز به بررسی فرمت داشته باشند
print("First 5 sample names:\n", expr_df.columns[:5].tolist())