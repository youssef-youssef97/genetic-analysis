PLINK="/home/youssef/Project/plink"

auto_input="snp_array/results/01_missingness/03_filtering/auto_filtered_data"
X_input="snp_array/results/01_missingness/03_filtering/X_filtered_data"
Y_input="snp_array/results/01_missingness/03_filtering/Y_filtered_data"

output="snp_array/results/01_missingness/04_re_assessment"
mkdir -p "$output"

# 1. Autosomal missingness
"$PLINK" --bfile "$auto_input" \
         --missing \
         --out "$output/auto_missingness"

# 2. X chromosome missingness (non-PAR)
"$PLINK" --bfile "$X_input" \
         --allow-extra-chr \
         --missing \
         --out "$output/X_missingness"

# 3. Y chromosome missingness
"$PLINK" --bfile "$Y_input" \
         --allow-extra-chr \
         --missing \
         --out "$output/Y_missingness"