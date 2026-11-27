dx run app-swiss-army-knife \
  -iin="file-JG46Gy04Yjyz3F4pf5x9XY2F" \
  -iin="file-GjPxp3Q4qv8Vk76xFVjfyPgJ" \
  -iin="file-JG4fX2Q4Yjyq5V9Q276Kyqjj" \
  -icmd='bedtools slop -header -i GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_5bp_v1.0.0.bed -g *.fai -b 495 > GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_unmerged_v1.0.0.bed && bedtools sort -header -i GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_unmerged_v1.0.0.bed | bedtools merge -i - > GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_v1.0.0.bed && bash test_slop.sh GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_5bp_v1.0.0.bed GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_unmerged_v1.0.0.bed *.fai 495 GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_v1.0.0.bed | tee GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_v1.0.0.slop_tests.txt' \
  --destination "/results/" \
  --instance-type mem1_ssd1_v2_x2 \
  --name "bedtools slop +/-495 bp and merge" \
  --tag slop495 \
  -y
