PLINK="/home/youssef/Project/plink"

auto_input="snp_array/results/00_sample_matching/auto_matched_data"
XY_input="snp_array/results/00_sample_matching/XY_matched_data"

output="snp_array/results/01_missingness/01_assessment"
mkdir -p "$output"

# 1. Autosomal missingness
"$PLINK" --bfile "$auto_input" \
         --missing \
         --out "$output/auto_missingness"

# 2. Split PAR regions
"$PLINK" --bfile "$XY_input" \
         --allow-extra-chr \
         --split-x hg38 \
         --make-bed \
         --out "$output/XY_split"

# 3. X chromosome missingness (non-PAR)
"$PLINK" --bfile "$output/XY_split" \
         --allow-extra-chr \
         --chr X \
         --missing \
         --out "$output/X_missingness"

# 4. Y chromosome missingness
"$PLINK" --bfile "$output/XY_split" \
         --allow-extra-chr \
         --chr 24 \
         --missing \
         --out "$output/Y_missingness"
         