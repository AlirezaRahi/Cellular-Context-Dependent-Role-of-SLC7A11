import pandas as pd
import numpy as np
import xgboost as xgb
import shap
import matplotlib.pyplot as plt
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, classification_report
import os

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 1. آماده‌سازی هدف (Target) و ویژگی‌ها (Features)
def map_tumor_type(row):
    icd = str(row.get('icd_o_3_histology', ''))
    if icd == '9440/3': return 1
    elif icd in ['9382/3', '9401/3', '9450/3', '9451/3']: return 0
    disease = str(row.get('_primary_disease', '')).lower()
    if 'glioblastoma' in disease: return 1
    elif 'lower grade glioma' in disease or 'astrocytoma' in disease or 'oligodendroglioma' in disease: return 0
    return np.nan

df['Target_GBM'] = df.apply(map_tumor_type, axis=1)
df['age'] = pd.to_numeric(df['age_at_initial_pathologic_diagnosis'], errors='coerce')

features = ['SLC7A11', 'GPX4', 'ACSL4', 'GCLC', 'GCLM', 'SLC3A2', 'TFRC', 'AIFM2', 'age']
ml_df = df[features + ['Target_GBM']].dropna()

X = ml_df[features]
y = ml_df['Target_GBM']

# 2. تقسیم داده‌ها به آموزش و تست
X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42, stratify=y)
print(f"Training set: {X_train.shape}, Test set: {X_test.shape}")

# 3. ساخت و آموزش مدل XGBoost
model = xgb.XGBClassifier(
    n_estimators=100, 
    learning_rate=0.05, 
    max_depth=3, 
    random_state=42, 
    eval_metric='logloss',
    use_label_encoder=False
)
model.fit(X_train, y_train)

# ارزیابی مدل
y_pred = model.predict(X_test)
print("\n--- Model Evaluation ---")
print(f"Accuracy: {accuracy_score(y_test, y_pred):.3f}")
print(classification_report(y_test, y_pred))

# 4. استفاده از SHAP برای تفسیر مدل (Explainable AI)
print("\nGenerating SHAP plots (this may take a moment)...")

# ✅ رفع باگ نسخه‌های جدید XGBoost با SHAP (روش خود شما با کمی اصلاح)
try:
    explainer = shap.TreeExplainer(model)
    shap_values = explainer.shap_values(X_test)
    # برای نمودار Waterfall به آبجکت Explanation نیاز داریم
    shap_explanation = explainer(X_test) 
except ValueError:
    print("⚠️ Compatibility issue detected between XGBoost and SHAP. Using fallback method...")
    # روش جایگزین: استفاده از مدل پیش‌بینی مستقیم (Permutation Explainer)
    explainer = shap.Explainer(model.predict, X_train)
    shap_explanation = explainer(X_test)
    # استخراج مقادیر برای نمودار Summary
    shap_values = shap_explanation.values

# الف) نمودار Summary (اهمیت کلی ویژگی‌ها)
plt.figure(figsize=(10, 6))
shap.summary_plot(shap_values, X_test, show=False)
plt.title("SHAP Summary Plot: Feature Impact on GBM Prediction", fontsize=14)
plt.tight_layout()
plt.savefig(os.path.join(base_path, "SHAP_Summary_Plot.png"), dpi=300, bbox_inches='tight')
plt.show()

# ب) نمودار Waterfall برای یک بیمار نمونه (مشاهده سهم دقیق SLC7A11)
gbm_idx = np.where(y_test == 1)[0][0] 
plt.figure(figsize=(10, 6))
# در اینجا از shap_explanation استفاده می‌کنیم، نه shap_values
shap.plots.waterfall(shap_explanation[gbm_idx], show=False) 
plt.title(f"SHAP Waterfall Plot for a True GBM Patient", fontsize=14)
plt.tight_layout()
plt.savefig(os.path.join(base_path, "SHAP_Waterfall_Plot.png"), dpi=300, bbox_inches='tight')
plt.show()

print("✅ SHAP plots saved successfully!")