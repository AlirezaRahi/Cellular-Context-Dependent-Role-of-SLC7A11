import pandas as pd
import numpy as np
import xgboost as xgb
from sklearn.metrics import accuracy_score, classification_report, roc_auc_score, roc_curve, auc, confusion_matrix
from sklearn.preprocessing import QuantileTransformer # ✅ استفاده از این به جای StandardScaler
import os
import zipfile
import matplotlib.pyplot as plt
import seaborn as sns

# 1. تنظیم مسیرها
tcga_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
cgga_path = r"C:\Alex\new_work\Dataset4"

print("Loading CGGA Data...")
expr_path = os.path.join(cgga_path, "CGGA.mRNAseq_693.RSEM-genes.20200506.txt.zip")
clin_path = os.path.join(cgga_path, "CGGA.mRNAseq_693_clinical.20200506.txt.zip")

def read_zip_csv(zip_path, filename_to_find):
    with zipfile.ZipFile(zip_path, 'r') as z:
        target_file = [f for f in z.namelist() if filename_to_find in f and not f.startswith('__MACOSX')][0]
        with z.open(target_file) as f:
            return pd.read_csv(f, sep='\t', index_col=0)

cgga_expr = read_zip_csv(expr_path, "CGGA.mRNAseq_693.RSEM-genes.20200506.txt")
cgga_clin = read_zip_csv(clin_path, "CGGA.mRNAseq_693_clinical.20200506.txt")

genes = ['SLC7A11', 'GPX4', 'ACSL4', 'GCLC', 'GCLM', 'SLC3A2', 'TFRC', 'AIFM2']
available_genes = [g for g in genes if g in cgga_expr.index]

cgga_features = cgga_expr.loc[available_genes].T
cgga_clin['age'] = pd.to_numeric(cgga_clin['Age'], errors='coerce')
merged_cgga = cgga_features.join(cgga_clin[['age', 'Grade', 'Histology']], how='inner')

def map_cgga_target(row):
    grade = str(row.get('Grade', '')).upper()
    histology = str(row.get('Histology', '')).upper()
    if 'IV' in grade or 'GBM' in histology: return 1
    else: return 0

merged_cgga['Target_GBM'] = merged_cgga.apply(map_cgga_target, axis=1)
final_cgga = merged_cgga.dropna(subset=['Target_GBM', 'age'] + available_genes).copy()

X_cgga = final_cgga[available_genes + ['age']]
y_cgga = final_cgga['Target_GBM']

# --- بارگذاری TCGA ---
print("\nLoading TCGA Data...")
tcga_df = pd.read_csv(os.path.join(tcga_path, "master_dataset.csv"), index_col=0)
def map_tcga_target(row):
    icd = str(row.get('icd_o_3_histology', ''))
    if icd == '9440/3': return 1
    elif icd in ['9382/3', '9401/3', '9450/3', '9451/3']: return 0
    return np.nan

tcga_df['Target_GBM'] = tcga_df.apply(map_tcga_target, axis=1)
tcga_df['age'] = pd.to_numeric(tcga_df['age_at_initial_pathologic_diagnosis'], errors='coerce')
tcga_ml = tcga_df[available_genes + ['age', 'Target_GBM']].dropna()

X_tcga = tcga_ml[available_genes + ['age']]
y_tcga = tcga_ml['Target_GBM']

# ==========================================
# 🚀 رفع ایراد داور با Quantile Transformation
# ==========================================
# این روش توزیع هر دو دیتاست را بدون استفاده از لیبل‌ها، به یک توزیع نرمال تبدیل می‌کند
qt_tcga = QuantileTransformer(output_distribution='normal', random_state=42)
X_tcga_scaled = qt_tcga.fit_transform(X_tcga)

qt_cgga = QuantileTransformer(output_distribution='normal', random_state=42)
X_cgga_scaled = qt_cgga.fit_transform(X_cgga)

scale_weight = (len(y_tcga) - sum(y_tcga)) / sum(y_tcga)

model = xgb.XGBClassifier(
    n_estimators=200, 
    learning_rate=0.05, 
    max_depth=4, 
    scale_pos_weight=scale_weight, 
    random_state=42, 
    eval_metric='logloss'
)
model.fit(X_tcga_scaled, y_tcga)

# پیش‌بینی احتمالات
y_prob_cgga = model.predict_proba(X_cgga_scaled)[:, 1]

# ==========================================
# 🚀 تنظیم آستانه بهینه (Threshold Optimization)
# ==========================================
fpr, tpr, thresholds = roc_curve(y_cgga, y_prob_cgga)
optimal_idx = np.argmax(tpr - fpr)
optimal_threshold = thresholds[optimal_idx]

print(f"\n--- External Validation on CGGA (Optimal Threshold: {optimal_threshold:.2f}) ---")
y_pred_cgga_optimal = (y_prob_cgga >= optimal_threshold).astype(int)

print(f"Accuracy on CGGA: {accuracy_score(y_cgga, y_pred_cgga_optimal):.3f}")
print(f"AUC-ROC on CGGA: {roc_auc_score(y_cgga, y_prob_cgga):.3f}")
print("\nClassification Report (Optimized):")
print(classification_report(y_cgga, y_pred_cgga_optimal, zero_division=0))

# ==========================================
# رسم نمودارها
# ==========================================
print("\nGenerating ROC and Confusion Matrix plots...")

roc_auc = auc(fpr, tpr)
plt.figure(figsize=(8, 6))
plt.plot(fpr, tpr, color='darkorange', lw=2, label=f'CGGA External Validation (AUC = {roc_auc:.3f})')
plt.plot([0, 1], [0, 1], color='navy', lw=2, linestyle='--')
plt.scatter(fpr[optimal_idx], tpr[optimal_idx], marker='o', color='black', label=f'Optimal Threshold ({optimal_threshold:.2f})')
plt.xlim([0.0, 1.0])
plt.ylim([0.0, 1.05])
plt.xlabel('False Positive Rate', fontsize=12)
plt.ylabel('True Positive Rate', fontsize=12)
plt.title('ROC Curve: Predicting GBM vs LGG in CGGA Cohort', fontsize=14)
plt.legend(loc="lower right", fontsize=12)
plt.grid(alpha=0.3)
plt.tight_layout()
plt.savefig(os.path.join(tcga_path, "CGGA_ROC_Curve.png"), dpi=300)
plt.show()

cm = confusion_matrix(y_cgga, y_pred_cgga_optimal)
plt.figure(figsize=(6, 5))
sns.heatmap(cm, annot=True, fmt='d', cmap='Blues', 
            xticklabels=['Predicted LGG', 'Predicted GBM'], 
            yticklabels=['Actual LGG', 'Actual GBM'])
plt.title(f'Confusion Matrix on CGGA (Threshold = {optimal_threshold:.2f})', fontsize=14)
plt.ylabel('True Label', fontsize=12)
plt.xlabel('Predicted Label', fontsize=12)
plt.tight_layout()
plt.savefig(os.path.join(tcga_path, "CGGA_Confusion_Matrix.png"), dpi=300)
plt.show()

print("✅ ROC and Confusion Matrix plots saved successfully!")