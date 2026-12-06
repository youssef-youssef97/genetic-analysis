PLINK="/home/youssef/Project/plink"


output="snp_array/results/02_sex_check/03_filtering"
ambiguous="snp_array/results/02_sex_check/02_analysis/ambiguous_individuals.csv"

mkdir -p "$output"

awk -F',' 'BEGIN {OFS="\t"} NR>1 {print 0, $1, 0}' "$ambiguous" \
    > "$output/ambiguous_sex_update.txt"


"$PLINK" --bfile "snp_array/results/02_sex_check/01_assessment/XY_filtered_merged" \
         --update-sex "$output/ambiguous_sex_update.txt" \
         --make-bed \
         --out "$output/XY_sex_updated"