#!/bin/bash
# Run ggseg plots for multiple DTI measures (both pairwise and control comparisons)

# measures=("fa" "md" "ad" "rd")
measures=("fa" "md")

for measure in "${measures[@]}"; do
  echo "Running for DTI $measure (both pairwise and control comparisons)..."
  Rscript dti_ggseg_figs.R "$measure"
done

# in terminal, run: 
# chmod +x make_all_dti_ggseg_figs.sh
# ./make_all_dti_ggseg_figs.sh