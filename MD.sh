#!/bin/bash
# MD.sh - 处理单个RNA样本的MD标签（带断点续传）

set -e

source /saturn/pangb/conda/etc/profile.d/conda.sh
conda activate gbm_project

# 接收参数
patient_id=$1
sample_type=$2  
sra_id=$3
sample_dir=$4

# 设置路径
PROJECT_DIR="/saturn/pangb/project"
REFERENCE_FA="$PROJECT_DIR/reference/hg38/Homo_sapiens.GRCh38.dna.primary_assembly.fa"
THREADS=2

# 输出目录
output_dir="$sample_dir"
log_dir="$PROJECT_DIR/logs/individual_rna_md"
checkpoint_dir="$output_dir/checkpoints_md"
mkdir -p "$log_dir" "$checkpoint_dir"

# 开始日志记录
exec > >(tee "$log_dir/${patient_id}_${sample_type}_rna_md.log") 2>&1

echo "=== 开始处理 $patient_id $sample_type RNA样本MD标签: $sra_id ==="
echo "工作目录: $sample_dir"
echo "输出目录: $output_dir"
echo "参考基因组: $REFERENCE_FA"

# 检查点函数
checkpoint() {
    local step_name=$1
    touch "$checkpoint_dir/${step_name}.done"
    echo "✓ 检查点记录: $step_name"
}

is_step_done() {
    local step_name=$1
    [[ -f "$checkpoint_dir/${step_name}.done" ]]
}

# 检查输入文件
cd "$sample_dir"
input_bam="${sra_id}_marked_duplicates.bam"
output_bam="${sra_id}_marked_duplicates_md.bam"

if [[ ! -f "$input_bam" ]]; then
    echo "❌ 错误: 找不到输入BAM文件 $input_bam"
    exit 1
fi

if [[ ! -s "$input_bam" ]]; then
    echo "❌ 错误: 输入BAM文件为空 $input_bam"
    exit 1
fi

if [[ ! -f "$REFERENCE_FA" ]]; then
    echo "❌ 错误: 找不到参考基因组文件 $REFERENCE_FA"
    exit 1
fi

echo "✓ 输入文件验证成功"
echo "输入BAM: $input_bam"
echo "输出BAM: $output_bam"

# 1. 检查输入BAM完整性
if ! is_step_done "input_validation"; then
    echo "1. 验证输入BAM文件完整性..."
    
    # 检查BAM文件头
    if ! samtools view -H "$input_bam" > /dev/null 2>&1; then
        echo "❌ 错误: 输入BAM文件头损坏"
        exit 1
    fi
    
    # 检查BAM文件是否有读取
    read_count=$(samtools view -c "$input_bam" 2>/dev/null || echo 0)
    if [[ $read_count -eq 0 ]]; then
        echo "❌ 错误: 输入BAM文件没有读取数据"
        exit 1
    fi
    
    echo "✓ 输入BAM文件有效，包含 $read_count 条reads"
    checkpoint "input_validation"
else
    echo "1. 输入BAM验证 - 已完成，跳过"
fi

# 2. 运行samtools calmd添加MD标签 - 智能版本
if ! is_step_done "samtools_calmd"; then
    echo "2. 运行samtools calmd添加MD标签..."
    
    # 检查是否已经有输出文件
    if [[ -f "$output_bam" && -s "$output_bam" ]]; then
        echo "⚠️  发现已存在的MD标签BAM文件，跳过运行"
        
        # 验证输出文件完整性
        if samtools quickcheck "$output_bam" 2>/dev/null; then
            echo "✓ 现有输出BAM文件验证通过"
            checkpoint "samtools_calmd"
        else
            echo "⚠️ 现有输出BAM文件损坏，重新运行..."
            rm -f "$output_bam"
        fi
    fi
    
    # 如果输出文件不存在或已删除，则运行命令
    if [[ ! -f "$output_bam" ]]; then
        echo "开始运行samtools calmd..."
        samtools calmd -b --threads $THREADS "$input_bam" "$REFERENCE_FA" > "$output_bam"
        
        # 验证输出
        if [[ -f "$output_bam" && -s "$output_bam" ]]; then
            if samtools quickcheck "$output_bam" 2>/dev/null; then
                checkpoint "samtools_calmd"
                echo "✓ samtools calmd完成"
                
                # 验证输出文件读取数
                output_read_count=$(samtools view -c "$output_bam" 2>/dev/null || echo 0)
                echo "输出BAM包含 $output_read_count 条reads"
                
                if [[ $output_read_count -eq 0 ]]; then
                    echo "❌ 错误: 输出BAM文件没有读取数据"
                    exit 1
                fi
            else
                echo "❌ 错误: 输出BAM文件损坏"
                exit 1
            fi
        else
            echo "❌ 错误: samtools calmd输出文件异常"
            exit 1
        fi
    fi
else
    echo "2. samtools calmd - 已完成，跳过"
fi

# 3. 创建输出BAM索引 - 智能版本
if ! is_step_done "bam_index"; then
    echo "3. 创建输出BAM索引..."
    
    if [[ ! -f "$output_bam" ]]; then
        echo "❌ 错误: 找不到输出BAM文件"
        exit 1
    fi
    
    index_file="${output_bam}.bai"
    if [[ -f "$index_file" ]]; then
        echo "⚠️  发现已存在的BAM索引文件，跳过索引创建"
        checkpoint "bam_index"
    else
        samtools index "$output_bam"
        
        if [[ -f "$index_file" ]]; then
            checkpoint "bam_index"
            echo "✓ BAM索引创建完成"
        else
            echo "❌ BAM索引文件创建失败"
            exit 1
        fi
    fi
else
    echo "3. BAM索引创建 - 已完成，跳过"
fi

# 4. 验证最终输出 - 智能版本
if ! is_step_done "final_validation"; then
    echo "4. 验证最终输出文件..."
    
    required_files=(
        "$output_bam"
        "${output_bam}.bai"
    )
    
    for file in "${required_files[@]}"; do
        if [[ ! -f "$file" ]]; then
            echo "❌ 错误: 输出文件缺失: $file"
            exit 1
        fi
        
        if [[ ! -s "$file" ]]; then
            echo "❌ 错误: 输出文件为空: $file"
            exit 1
        fi
    done
    
    # 验证BAM文件完整性
    if ! samtools quickcheck "$output_bam" 2>/dev/null; then
        echo "❌ 错误: 最终BAM文件损坏"
        exit 1
    fi
    
    final_read_count=$(samtools view -c "$output_bam" 2>/dev/null || echo 0)
    echo "✓ 最终验证通过: 输出BAM包含 $final_read_count 条reads"
    
    checkpoint "final_validation"
else
    echo "4. 最终验证 - 已完成，跳过"
fi

# 5. 生成处理报告 - 智能版本
if ! is_step_done "generate_report"; then
    echo "5. 生成处理报告..."
    
    report_file="$output_dir/${sra_id}_md_processing_report.txt"
    
    {
        echo "RNA样本MD标签处理报告"
        echo "======================"
        echo "患者ID: $patient_id"
        echo "样本类型: $sample_type"
        echo "SRA ID: $sra_id"
        echo "处理时间: $(date)"
        echo ""
        echo "输入文件: $input_bam"
        echo "输出文件: $output_bam"
        echo "参考基因组: $REFERENCE_FA"
        echo ""
        echo "统计信息:"
        echo "- 输入reads数: $read_count"
        echo "- 输出reads数: $final_read_count"
        echo "- MD标签添加: 完成"
    } > "$report_file"
    
    checkpoint "generate_report"
    echo "✓ 处理报告生成完成: $report_file"
else
    echo "5. 报告生成 - 已完成，跳过"
fi

# 最终检查点
checkpoint "pipeline_complete"

# 输出结果摘要
echo "=== MD标签处理完成摘要 ==="
echo "输入BAM: $input_bam ($(du -h "$input_bam" | cut -f1))"
echo "输出BAM: $output_bam ($(du -h "$output_bam" | cut -f1))"
echo "索引文件: ${output_bam}.bai"
echo "处理报告: $output_dir/${sra_id}_md_processing_report.txt"

echo "🎉 $patient_id $sample_type RNA样本MD标签处理完成！"

# 可选：清理检查点文件
# echo "清理检查点文件..."
# rm -rf "$checkpoint_dir"