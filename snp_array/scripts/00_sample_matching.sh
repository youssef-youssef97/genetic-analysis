PLINK="/home/youssef/Project/plink"

auto_input="snp_array/data/1kg_omni_auto"
XY_input="snp_array/data/omni_XY"
output="snp_array/results/00_sample_matching"


awk 'NR>1 {print 0, $1}' snp_array/metadata/metadata.psam \
    > snp_array/metadata/matched_ids.txt


awk 'NR>1 {print 0, $1, $4}' snp_array/metadata/metadata.psam \
    > snp_array/metadata/sex_update.txt

"$PLINK" --bfile "$auto_input" \
         --keep snp_array/metadata/matched_ids.txt \
         --update-sex snp_array/metadata/sex_update.txt \
         --make-bed \
         --out "$output/auto_matched_data"

"$PLINK" --bfile "$XY_input" \
         --keep snp_array/metadata/matched_ids.txt \
         --update-sex snp_array/metadata/sex_update.txt \
         --allow-extra-chr \
         --make-bed \
         --out "$output/XY_matched_data"
