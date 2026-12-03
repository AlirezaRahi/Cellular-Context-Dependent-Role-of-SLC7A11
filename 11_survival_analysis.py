import pandas as pd
import numpy as np
from lifelines import CoxPHFitter
import os
import zipfile

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
cgga_path = r"C:\Alex\new_work\Dataset4"

# بارگذاری دیتای CGGA
expr_path = os.path.join(cgga_path, "CGGA.mRNAseq_693.RSEM-genes.20200506.txt.zip")
clin_path = os.path.join(cgga_path, "CGGA.mRNAseq_693_clinical.20200506.txt.zip")

def read_zip_csv(zip_path, filename_to_find):
    with zipfile.ZipFile(zip_path, 'r') as z:
        target_file = [f for f in z.namelist() if filename_to_find in f and not f.startswith('__MACOSX')][0]
        with z.open(target_file) as f:
            return pd.read_csv(f, sep='\t', index_col=0)

cgga_expr = read_zip_csv(expr_path, "CGGA.mRNAseq_693.RSEM-genes.20200506.txt")
cgga_clin = read_zip_csv(clin_path, "CGGA.mRNAseq_693_clinical.20200506.txt")

cgga_features = cgga_expr.loc[['SLC7A11']].T
df = cgga_features.join(cgga_clin[['Grade', 'Age', 'OS', 'Censor (alive=0; dead=1)']], how='inner')
df = df.rename(columns={'OS': 'OS_Time', 'Censor (alive=0; dead=1)': 'Event'})

# تبدیل به عدد و حذف NaN
df['OS_Time'] = pd.to_numeric(df['OS_Time'], errors='coerce')
df['Event'] = pd.to_numeric(df['Event'], errors='coerce')
df['Age'] = pd.to_numeric(df['Age'], errors='coerce')
df = df.dropna()

# تبدیل گرید به عدد (WHO II=2, III=3, IV=4)
def grade_to_num(g):
    g = str(g).upper()
    if 'II' in g: return 2
    elif 'III' in g: return 3
    elif 'IV' in g: return 4
    return np.nan

df['Grade_Num'] = df['Grade'].apply(grade_to_num)
df = df.dropna()

# آموزش مدل کاکس چندمتغیره
cox_data = df[['OS_Time', 'Event', 'SLC7A11', 'Age', 'Grade_Num']]
cph = CoxPHFitter()
cph.fit(cox_data, duration_col='OS_Time', event_col='Event')

# نمایش نتایج
cph.print_summary()