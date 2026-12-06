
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


df = df.merge(metadata[["IID", "SuperPop", "SEX"]], on="IID", how="left")

# Calculate observed heterozygosity
df["HET"] = (df["N(NM)"] - df["O(HOM)"]) / df["N(NM)"]

afr_min = df[df["SuperPop"] == "AFR"].nsmallest(1, "HET")

print(
    afr_min[
        ["IID", "HET", "O(HOM)", "E(HOM)", "N(NM)", "F"]
    ].to_string(index=False)
)

print("\nThis individual's sex is:", afr_min["SEX"].iloc[0], "\n")

print(
    df[df["SuperPop"] == "AFR"][
        ["HET", "O(HOM)", "E(HOM)", "N(NM)", "F"]
    ].describe(
        percentiles=[0.01, 0.05, 0.50, 0.95, 0.99]
    )
)

