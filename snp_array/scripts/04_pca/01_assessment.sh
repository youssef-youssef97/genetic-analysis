
PLINK="/home/youssef/Project/plink"

input="snp_array/results/01_missingness/03_filtering/auto_filtered_data" 

output="snp_array/results/04_pca/01_assessment"

mkdir -p "$output"


# Step 1: LD pruning
"$PLINK" \
  --bfile "$input" \
  --indep-pairwise 50 5 0.2 \
  --out "$output/auto_pruning"


# Step 2: Heterozygosity assessment using LD-pruned SNPs
# It is better to apply the LD pruning first to discover the outliers.
"$PLINK" \
  --bfile "$input" \
  --extract "$output/auto_pruning.prune.in" \ 
  --pca 20 \
  --out "$output/pca_results"
