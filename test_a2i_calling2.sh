#!/bin/bash
# REDItools3 位点初步筛查

set -e

source /saturn/pangb/conda/etc/profile.d/conda.sh
conda activate gbm_py310

# 接收参数
patient_id=$1
sample_type=$2
rna_sra_id=$3
dna_sra_id=$4

# 设置路径
PROJECT_DIR="/saturn/pangb/project"
REFERENCE_DIR="$PROJECT_DIR/reference/hg38"
REFERENCE_FASTA="$REFERENCE_DIR/Homo_sapiens.GRCh38.dna.primary_assembly.fa"

# 样本目录
rna_sample_dir="$PROJECT_DIR/${patient_id}/${sample_type}/rna"
dna_sample_dir="$PROJECT_DIR/${patient_id}/${sample_type}/dna"

rna_bam="$rna_sample_dir/${rna_sra_id}_marked_duplicates_md.bam"
dna_bam="$dna_sample_dir/${dna_sra_id}_marked_duplicates.bam"

a2i_dir="$PROJECT_DIR/${patient_id}/${sample_type}/a2i_output"
log_dir="$PROJECT_DIR/logs/test_a2i_calling_2"

mkdir -p "$a2i_dir" "$log_dir"

exec > >(tee "$log_dir/${patient_id}_${sample_type}_a2i_reditools3.log") 2>&1

echo "=== A-to-I RNA编辑检测 (REDItools3) - 正确流程 ==="
echo "样本: $patient_id $sample_type"
echo "RNA: $rna_sra_id, DNA: $dna_sra_id"
echo "开始时间: $(date)"

# 1. 第一步：从RNA BAM检测编辑事件
echo "1. 从RNA BAM检测候选编辑位点..."
rna_candidates="$a2i_dir/${patient_id}_${sample_type}_rna_candidates.txt"

python -m reditools analyze \
    "$rna_bam" \
    --reference "$REFERENCE_FASTA" \
    --output "$rna_candidates" \
    --min-read-quality 30 \
    --min-base-quality 30 \
    --min-read-depth 10 \
    --threads 4 \
    --variants AG

echo "RNA候选位点数量: $(($(wc -l < "$rna_candidates") -1))"

# 2. 第二步：从DNA BAM检测基因组变异
echo "2. 从DNA BAM检测基因组变异位点..."
dna_variants="$a2i_dir/${patient_id}_${sample_type}_dna_variants.txt"

python -m reditools analyze \
    "$dna_bam" \
    --reference "$REFERENCE_FASTA" \
    --output "$dna_variants" \
    --min-read-quality 30 \
    --min-base-quality 30 \
    --min-read-depth 10 \
    --threads 4 \
    --variants AG

echo "DNA变异位点数量: $(($(wc -l < "$dna_variants") -1))"

# 3. 第三步：使用annotate工具进行DNA验证
echo "3. 使用DNA数据验证RNA编辑位点..."
validated_sites="$a2i_dir/${patient_id}_${sample_type}_validated_sites.txt"

python -m reditools annotate "$rna_candidates" "$dna_variants" > "$validated_sites"
    

echo "DNA验证完成，验证后位点数量: $(($(wc -l < "$validated_sites") -1))"

# 4. 第四步：过滤真正的RNA编辑位点
echo "4. 过滤真正的RNA编辑位点..."
final_sites="$a2i_dir/${patient_id}_${sample_type}_final_sites.txt"

# 保留标题行
head -1 "$validated_sites" > "$final_sites"

# 过滤条件：
# - 编辑频率 ≥ 5% 
# - DNA中无变异 (gFrequency为0或很低)
# - 足够的覆盖度
awk '
NR>1 {
    # 编辑频率 ≥ 5%
    if (NF == 17 && $12 >= 0.05) {
        # DNA频率为0或很低 (< 1%)，说明不是基因组变异
        if ($17 == "-" || $17 < 0.01) {
            print $0
        }
    }
}' "$validated_sites" >> "$final_sites"

echo "=== 处理完成 ==="
echo "最终RNA编辑位点数量: $(($(wc -l < "$final_sites") -1))"
echo "结束时间: $(date)"

