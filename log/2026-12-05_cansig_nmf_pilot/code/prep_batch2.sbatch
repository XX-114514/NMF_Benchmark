#!/bin/bash -l
#SBATCH --job-name=prep_b2
#SBATCH --partition=regular
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=04:00:00
#SBATCH --output=<PROJECT_ROOT>/cansig_pilot/logs/prep_batch2_%j.out
# 第二批数据准备：s00（建 h5ad）→ s01（CanSig 预处理）→ s02（统一输入）→ s02c（GeneNMF 输入）
cd <PROJECT_ROOT>
PY=<ENV_ROOT>/conda/scanpy/bin/python
E=data/3ca/extracted
for x in "Yuan2018_Brain Yuan_brain yuan_brain" "Couturier2020_Brain Couturier_brain couturier_brain" \
         "Wang2019_Brain Wang_brain wang_brain" "Bischoff2021_Lung Bischoff_lung bischoff_lung" \
         "Laughney2020_Lung Laughney_lung laughney_lung" "Wu2021_Breast Wu_breast wu_breast"; do
  set -- $x
  echo "======== $3"
  $PY -I cansig_pilot/scripts/s00_build_h5ad.py $E/Data_$1/Data_$1 $2 data/raw 2>&1 | grep "^\[\|^ \|Error"
  $PY -I cansig_pilot/scripts/s01_preprocess_cansig.py $3 2>&1 | grep -E "^\[|Removed|Error|error"
  $PY -I cansig_pilot/scripts/s02_make_inputs.py $3 2>&1 | grep "^\[\|Error"
  $PY -I cansig_pilot/scripts/s02c_export_for_genenmf.py $3 2>&1 | grep "^\[\|Error"
done
echo PREP_DONE
