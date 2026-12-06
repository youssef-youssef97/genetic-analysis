PLINK="/home/youssef/Project/plink"

auto_input="snp_array/results/00_sample_matching/auto_matched_data"
XY_input="snp_array/results/00_sample_matching/XY_matched_data"

output="snp_array/results/01_missingness/03_filtering"
mkdir -p "$output"

# 1. Autosomes
"$PLINK" --bfile "$auto_input" \
         --geno 0.05 \
         --make-bed \
         --out "$output/auto_filtered_data"

# 2. Split PAR regions
"$PLINK" --bfile "$XY_input" \
         --allow-extra-chr \
         --split-x hg38 \
         --make-bed \
         --out "$output/XY_split"

# 3. X chromosome (non-PAR)
"$PLINK" --bfile "$output/XY_split" \
         --allow-extra-chr \
         --chr X \
         --geno 0.05 \
         --make-bed \
         --out "$output/X_filtered_data"

# 4. Y chromosome
"$PLINK" --bfile "$output/XY_split" \
         --allow-extra-chr \
         --chr 24 \
         --geno 0.05 \
         --make-bed \
         --out "$output/Y_filtered_data"