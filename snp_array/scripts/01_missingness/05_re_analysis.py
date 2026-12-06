import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

output = "snp_array/results/01_missingness/05_re_analysis"
os.makedirs(output, exist_ok=True)

df1 = pd.read_csv("snp_array/results/01_missingness/04_re_assessment/auto_missingness.imiss", sep=r"\s+")
df2 = pd.read_csv("snp_array/results/01_missingness/04_re_assessment/auto_missingness.lmiss", sep=r"\s+")
df3 = pd.read_csv("snp_array/results/01_missingness/04_re_assessment/X_missingness.imiss", sep=r"\s+")
df4 = pd.read_csv("snp_array/results/01_missingness/04_re_assessment/X_missingness.lmiss", sep=r"\s+")
df5 = pd.read_csv("snp_array/results/01_missingness/04_re_assessment/Y_missingness.imiss", sep=r"\s+")
df6 = pd.read_csv("snp_array/results/01_missingness/04_re_assessment/Y_missingness.lmiss", sep=r"\s+")

# Calculate Call Rate
for df in [df1, df2, df3, df4, df5, df6]:
    df["CALL_RATE"] = 1 - df["F_MISS"]

datasets = [
    ("Auto Samples", "auto_samples", df1),
    ("Auto SNPs", "auto_snps", df2),
    ("X Samples", "X_samples", df3),
    ("X SNPs", "X_snps", df4),
    ("Y Samples", "Y_samples", df5),
    ("Y SNPs", "Y_snps", df6)
]

# Summary statistics
with open(f"{output}/missingness_summary.txt", "w") as f:
    for name, _, df in datasets:

        for metric in ["F_MISS", "CALL_RATE"]:
            f.write(f"\n{name} - {metric}\n")
            f.write("=" * 40 + "\n")

            f.write(str(df[metric].describe(
                percentiles=[0.1, 0.25, 0.50, 0.75, 0.95, 0.99]
            )))

            thresholds = (
                [0.01, 0.02, 0.05] if metric == "F_MISS"
                else [0.99, 0.98, 0.95]
            )

            for threshold in thresholds:
                count = (
                    (df[metric] > threshold).sum()
                    if metric == "F_MISS"
                    else (df[metric] < threshold).sum()
                )

                percentage = count / len(df) * 100
                f.write(
                    f"\nPercentage of records beyond {threshold}: "
                    f"{percentage:.2f}%"
                )

            f.write("\n\n")

# Histograms and BoxPlots
for _, name, df in datasets:

    for metric in ["F_MISS", "CALL_RATE"]:

        # Histogram
        plt.figure()
        sns.histplot(df[metric].dropna(), bins=100)
        plt.xlabel(metric)
        plt.title(f"{name} - {metric}")
        plt.savefig(f"{output}/{name}_{metric}_histogram.png")
        plt.close()

        # BoxPlot
        plt.figure()
        sns.boxplot(x=df[metric].dropna())
        plt.xlabel(metric)
        plt.title(f"{name} - {metric}")
        plt.savefig(f"{output}/{name}_{metric}_boxplot.png")
        plt.close()