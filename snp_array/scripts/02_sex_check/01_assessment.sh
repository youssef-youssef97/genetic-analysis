PLINK="/home/youssef/Project/plink"

X_input="snp_array/results/01_missingness/03_filtering/X_filtered_data"
Y_input="snp_array/results/01_missingness/03_filtering/Y_filtered_data"

output="snp_array/results/02_sex_check/01_assessment"

mkdir -p "$output"

# 1. Merge filtered X and Y
"$PLINK" --bfile "$X_input" \
         --bmerge "$Y_input" \
         --allow-extra-chr \
         --make-bed \
         --out "$output/XY_filtered_merged"

# 2. X chromosome sex check
"$PLINK" --bfile "$output/XY_filtered_merged" \
         --allow-extra-chr \
         --check-sex \
         --out "$output/sex_check"

# 3. Y chromosome missingness
"$PLINK" --bfile "$output/XY_filtered_merged" \
         --allow-extra-chr \
         --chr 24 \
         --missing \
         --out "$output/Y_missingness"

# 4. Export non-PAR X genotypes
"$PLINK" --bfile "$output/XY_filtered_merged" \
         --allow-extra-chr \
         --chr X \
         --recode A \
         --out "$output/X_genotypes"
         
# 5. Export non-PAR Y genotypes
"$PLINK" --bfile "$output/XY_filtered_merged" \
         --allow-extra-chr \
         --chr 24 \
         --recode A \
         --out "$output/Y_genotypes"