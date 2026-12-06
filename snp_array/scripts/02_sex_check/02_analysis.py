import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

output = "snp_array/results/02_sex_check/02_analysis"
os.makedirs(output, exist_ok=True)

# 1. Load X genotypes and Y sample missingness
df_x = pd.read_csv("snp_array/results/02_sex_check/01_assessment/X_genotypes.raw", sep=r"\s+")

df_y = pd.read_csv("snp_array/results/02_sex_check/01_assessment/Y_missingness.imiss",sep=r"\s+")

# 2. Extract X SNP genotype columns (columns after PHENOTYPE)
snp_cols = df_x.columns[6:]
genotypes = df_x[snp_cols].apply(pd.to_numeric, errors="coerce")

# 3. Calculate X homozygosity rate for each individual
# In PLINK additive coding: 0 and 2 = homozygous; 1 = heterozygous
called = genotypes.notna()
homozygous = genotypes.isin([0, 2])

df_x["X_HOM_RATE"] = (
    homozygous.sum(axis=1) / called.sum(axis=1)
)

# 4. Calculate Y call rate
df_y["Y_CALL_RATE"] = np.where(
    df_y["N_GENO"] == 0,
    0,
    1 - df_y["F_MISS"]
)




# 5. Merge X and Y measurements using individual IDs
df = df_x.merge(
    df_y[["FID", "IID", "Y_CALL_RATE", "N_GENO"]],
    on=["FID", "IID"],
    how="inner"
)

# Check Statement
print("\n", ((df["SEX"] == 2) & (df["N_GENO"] != 0)).sum())

# 6. Apply the paper's classification rules
conditions = [
    (df["X_HOM_RATE"] > 0.9) & (df["Y_CALL_RATE"] > 0.9),
    (df["X_HOM_RATE"] < 0.9) & (df["Y_CALL_RATE"] < 0.4)
]

df["CLASSIFICATION"] = np.select(
    conditions,
    ["XY", "XX"],
    default="Ambiguous"
)

# 7. Summary statistics
summary = df["CLASSIFICATION"].value_counts()

with open(f"{output}/sex_check_summary.txt", "w") as f:

    # Classification summary
    f.write("Sex Classification Summary\n")
    f.write("==========================\n\n")

    for category in ["XY", "XX", "Ambiguous"]:
        count = (df["CLASSIFICATION"] == category).sum()
        percentage = count / len(df) * 100

        f.write(f"{category}: {count} ({percentage:.2f}%)\n")

    # X homozygosity statistics
    f.write("\n\nX Homozygosity Rate Statistics\n")
    f.write("==============================\n")
    f.write(str(df["X_HOM_RATE"].describe(
        percentiles=[0.1, 0.25, 0.5, 0.75, 0.9]
    )))

    # Y call rate statistics
    f.write("\n\nY Call Rate Statistics\n")
    f.write("======================\n")
    f.write(str(df["Y_CALL_RATE"].describe(
        percentiles=[0.1, 0.25, 0.5, 0.75, 0.9]
    )))

    # Classification vs recorded sex
    f.write("\n\nClassification by Original Recorded Sex\n")
    f.write("========================================\n")
    f.write(str(pd.crosstab(
        df["SEX"], df["CLASSIFICATION"]
    )))
    f.write("\n")

ambiguous = df[df["CLASSIFICATION"] == "Ambiguous"].copy()

ambiguous["AMBIGUITY_REASON"] = np.select(
    [
        (ambiguous["SEX"] == 1) &
        (ambiguous["X_HOM_RATE"] > 0.9),

        (ambiguous["SEX"] == 1) &
        (ambiguous["X_HOM_RATE"] < 0.9),

        (ambiguous["SEX"] == 2) &
        (ambiguous["X_HOM_RATE"] > 0.9)
    ],
    [
        "Male: Reduced Y call rate",
        "Male: Female-like X homozygosity",
        "Female: Excessive X homozygosity"
    ],
    default="Other"
)

ambiguous[
    ["IID", "SEX", "X_HOM_RATE", "Y_CALL_RATE", "AMBIGUITY_REASON"]
].to_csv(
    f"{output}/ambiguous_individuals.csv",
    index=False
)

# # 8. Save individual results
# df.to_csv(
#     f"{output}/sex_classification.csv",
#     index=False
# )


plt.figure(figsize=(8, 6))

males = df["SEX"] == 1
females = df["SEX"] == 2

plt.scatter(
    df.loc[males, "X_HOM_RATE"],
    df.loc[males, "Y_CALL_RATE"],
    color="red", marker="^", label="Males", alpha=0.7
)

plt.scatter(
    df.loc[females, "X_HOM_RATE"],
    df.loc[females, "Y_CALL_RATE"],
    color="green", marker="+", label="Females", alpha=0.7
)

plt.axvline(x=0.9, color="black", linestyle="--")
plt.axhline(y=0.9, color="black", linestyle="--")
plt.axhline(y=0.4, color="black", linestyle="--")

plt.xlabel("X Homozygosity Rate")
plt.ylabel("Y Call Rate")
plt.title("Sex Classification")
plt.legend()
plt.grid(alpha=0.2)
plt.tight_layout()

plt.savefig(f"{output}/sex_classification_scatter.png", dpi=300)
plt.show()