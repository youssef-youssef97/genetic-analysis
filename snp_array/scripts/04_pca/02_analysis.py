import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

input_file = "snp_array/results/04_pca/01_assessment/pca_results.eigenvec"
metadata_file = "snp_array/metadata/metadata.psam"


output = "snp_array/results/04_pca/02_analysis"
os.makedirs(output, exist_ok=True)

# Load PCA results
pca = pd.read_csv(input_file, sep=r"\s+")

pca.columns = ["FID", "IID"] + [f"PC{i-1}" for i in range(2, pca.shape[1])]

# Load population metadata
metadata = pd.read_csv(metadata_file, sep="\t")
# print(metadata.columns.tolist())

# Merge PCA with metadata
df = pca.merge(metadata, left_on="IID", right_on="#IID", how="left")

# Plot
plt.figure(figsize=(10, 7))

sns.scatterplot(
    data=df[df["IID"] != "NA20314"],
    x="PC1",
    y="PC2",
    hue="SuperPop",
    s=35
)

outlier = df[df["IID"] == "NA20314"]

plt.scatter(
    outlier["PC1"],
    outlier["PC2"],
    color="red",
    s=150,
    marker="X",
    label="NA20314"
)

plt.legend()

plt.title("PCA by Superpopulation")
plt.xlabel("PC1")
plt.ylabel("PC2")
plt.tight_layout()

plt.savefig(f"{output}/pca_superpopulation.png", dpi=300)
plt.show()