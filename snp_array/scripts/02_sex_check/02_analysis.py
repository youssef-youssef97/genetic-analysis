
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os

input_dir = "snp_array/results/02_sex_check/01_assessment"
output = "snp_array/results/02_sex_check/02_analysis"

os.makedirs(output, exist_ok=True)

# 1. Load X and Y genotypes

df_x = pd.read_csv(f"{input_dir}/X_genotypes.raw", sep=r"\s+")
df_y = pd.read_csv(f"{input_dir}/Y_genotypes.raw", sep=r"\s+")


# 2. Calculate X Homozygosity Rate

x_snp_cols = df_x.columns[6:]
x_genotypes = df_x[x_snp_cols].apply(pd.to_numeric, errors="coerce")

x_called = x_genotypes.notna()
x_homozygous = x_genotypes.isin([0, 2])

df_x["X_HOM_RATE"] = (
    x_homozygous.sum(axis=1) /
    x_called.sum(axis=1).replace(0, np.nan)
)

# 3. Calculate Y Call Rate

y_snp_cols = df_y.columns[6:]
y_genotypes = df_y[y_snp_cols].apply(pd.to_numeric, errors="coerce")
df_y["N_GENO"] = y_genotypes.notna().sum(axis=1)
df_y["Y_CALL_RATE"] = (y_genotypes.notna().mean(axis=1))


# 4. Merge X and Y measurements

df = df_x.merge(
    df_y[["FID", "IID", "Y_CALL_RATE", "N_GENO"]],
    on=["FID", "IID"],
    how="inner"
)


# Check nonmissing Y genotypes in recorded females
print(
    "\nNonmissing Y genotypes in recorded females:",
    ((df["SEX"] == 2) & (df["N_GENO"] > 0)).sum()
)


# 5. Sex Classification

conditions = [
    (df["X_HOM_RATE"] > 0.9) &
    (df["Y_CALL_RATE"] > 0.9),

    (df["X_HOM_RATE"] < 0.9) &
    (df["Y_CALL_RATE"] < 0.4)
]

df["CLASSIFICATION"] = np.select(
    conditions,
    ["XY", "XX"],
    default="Ambiguous"
)


# 6. Ambiguous Individuals and Reasons

ambiguous = df[
    df["CLASSIFICATION"] == "Ambiguous"
].copy()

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
    [
        "IID",
        "SEX",
        "X_HOM_RATE",
        "Y_CALL_RATE",
        "AMBIGUITY_REASON"
    ]
].to_csv(
    f"{output}/ambiguous_individuals.csv",
    index=False
)


# 7. Summary Statistics

with open(f"{output}/sex_check_summary.txt", "w") as f:

    f.write("Sex Classification Summary\n")
    f.write("==========================\n\n")

    for category in ["XY", "XX", "Ambiguous"]:

        count = (df["CLASSIFICATION"] == category).sum()
        percentage = count / len(df) * 100

        f.write(
            f"{category}: {count} ({percentage:.2f}%)\n"
        )

    f.write("\n\nX Homozygosity Rate Statistics\n")
    f.write("==============================\n")

    f.write(
        str(df["X_HOM_RATE"].describe(
            percentiles=[0.1, 0.25, 0.5, 0.75, 0.9]
        ))
    )

    f.write("\n\nY Call Rate Statistics\n")
    f.write("======================\n")

    f.write(
        str(df["Y_CALL_RATE"].describe(
            percentiles=[0.1, 0.25, 0.5, 0.75, 0.9]
        ))
    )

    f.write("\n\nClassification vs Original Recorded Sex\n")
    f.write("========================================\n")

    f.write(
        str(pd.crosstab(
            df["SEX"],
            df["CLASSIFICATION"]
        ))
    )

    f.write("\n")


# 8. Sex Classification Scatter Plot

plt.figure(figsize=(8, 6))

males = df["SEX"] == 1
females = df["SEX"] == 2

plt.scatter(
    df.loc[males, "X_HOM_RATE"],
    df.loc[males, "Y_CALL_RATE"],
    color="red",
    marker="^",
    label="Males",
    alpha=0.7
)

plt.scatter(
    df.loc[females, "X_HOM_RATE"],
    df.loc[females, "Y_CALL_RATE"],
    color="green",
    marker="+",
    label="Females",
    alpha=0.7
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

plt.savefig(
    f"{output}/sex_classification_scatter.png",
    dpi=300
)

plt.show()
