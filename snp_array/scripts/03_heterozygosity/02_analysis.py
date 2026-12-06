
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

input_file = "snp_array/results/03_heterozygosity/01_assessment/auto_heterozygosity.het"

output = "snp_array/results/03_heterozygosity/02_analysis"

os.makedirs(output, exist_ok=True)

df = pd.read_csv(input_file, sep=r"\s+")
metadata = pd.read_csv("snp_array/metadata/metadata.psam", sep=r"\s+")
metadata = metadata.rename(columns={"#IID": "IID"})


df = df.merge(metadata[["IID", "SuperPop"]], on="IID", how="left")

# Calculate observed heterozygosity
df["HET"] = (df["N(NM)"] - df["O(HOM)"]) / df["N(NM)"]

# Histogram + KDE
plt.figure(figsize=(9, 5))
sns.histplot(data=df, x="F", hue="SuperPop", bins=100, kde=True, element="step", fill=False)

plt.xlabel("Inbreeding Coefficient (F)")
plt.ylabel("Number of Individuals")
plt.title("Distribution of F")
plt.tight_layout()

plt.savefig(f"{output}/F_distribution.png",
            dpi=300, bbox_inches="tight")
plt.close()
#===================================
plt.figure(figsize=(9, 5))
sns.histplot(data=df, x="HET", hue="SuperPop", bins=100, kde=True, element="step", fill=False)

plt.xlabel("Het")
plt.ylabel("Number of Individuals")
plt.title("Distribution of HET")
plt.tight_layout()

plt.savefig(f"{output}/HET_distribution.png",
            dpi=300, bbox_inches="tight")
plt.close()

# Overall summary statistics
with open(f"{output}/heterozygosity_summary.txt", "w") as f:
    f.write("OVERALL SUMMARY\n")

    for col in ["HET", "O(HOM)", "E(HOM)", "N(NM)", "F"]:
        f.write(f"\n{col} Statistics\n")
        f.write(str(df[col].describe(
            percentiles=[0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99]
        )))
        f.write("\n")


# Per-population summary statistics
with open(f"{output}/heterozygosity_summary.txt", "a") as f:
    for pop, group in df.groupby("SuperPop"):
        f.write(f"\n\n{'='*40}\n")
        f.write(f"POPULATION: {pop}\n")
        f.write(f"{'='*40}\n")

        for col in ["HET", "O(HOM)", "E(HOM)", "N(NM)", "F"]:
            f.write(f"\n{col} Statistics\n")
            f.write(str(group[col].describe(
                percentiles=[0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99]
            )))
            f.write("\n")