import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr, spearmanr
import os

base_path = r"C:\Alex\Projects\medai_env_py3.10\00-python_new_project\SLC7A11"
df = pd.read_csv(os.path.join(base_path, "master_dataset.csv"), index_col=0)

# 1. انتخاب ژن‌های مورد نظر
genes = ['SLC7A11', 'GPX4', 'ACSL4', 'GCLC', 'GCLM', 'SLC3A2', 'TFRC', 'AIFM2']
# اطمینان از وجود ژن‌ها
available_genes = [g for g in genes if g in df.columns]
data = df[available_genes].dropna()

# 2. محاسبه ماتریس همبستگی (Spearman)
corr_matrix = data.corr(method='spearman')

# 3. رسم Heatmap
plt.figure(figsize=(10, 8))
sns.heatmap(corr_matrix, annot=True, cmap='coolwarm', fmt=".2f", vmin=-1, vmax=1, 
            square=True, linewidths=.5, cbar_kws={"shrink": .8})
plt.title('Correlation of SLC7A11 with Ferroptosis-Related Genes', fontsize=16, pad=20)
plt.tight_layout()
plot_path1 = os.path.join(base_path, "Ferroptosis_Correlation_Heatmap.png")
plt.savefig(plot_path1, dpi=300)
plt.show()

# 4. رسم نمودار پراکندگی (Scatter Plot) برای SLC7A11 و GPX4
plt.figure(figsize=(8, 6))
sns.regplot(x='SLC7A11', y='GPX4', data=data, scatter_kws={'alpha':0.5, 'color':'#1f77b4'}, 
            line_kws={'color':'red', 'linewidth':2})
# محاسبه p-value برای پیرسون
r, p = pearsonr(data['SLC7A11'], data['GPX4'])
plt.title(f'SLC7A11 vs GPX4 Expression\nPearson r = {r:.2f}, p-value = {p:.2e}', fontsize=14)
plt.xlabel('SLC7A11 Expression (Log2)', fontsize=12)
plt.ylabel('GPX4 Expression (Log2)', fontsize=12)
plt.tight_layout()
plot_path2 = os.path.join(base_path, "SLC7A11_vs_GPX4_Scatter.png")
plt.savefig(plot_path2, dpi=300)
plt.show()

print(f"✅ Correlation plots saved to:\n{plot_path1}\n{plot_path2}")