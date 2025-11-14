#!/bin/bash
# run_single_rna_qc.sh - 处理单个RNA样本的完整流程（智能断点续传）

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
REFERENCE_DIR="$PROJECT_DIR/reference/hg38"
GENOME_DIR="$REFERENCE_DIR/star_index"
THREADS=2

# 输出目录
output_dir="$sample_dir"
log_dir="$PROJECT_DIR/logs/individual"
checkpoint_dir="$output_dir/checkpoints"
mkdir -p "$log_dir" "$checkpoint_dir"

# 开始日志记录
exec > >(tee "$log_dir/${patient_id}_${sample_type}_rna.log") 2>&1

echo "=== 开始处理 $patient_id $sample_type RNA样本: $sra_id ==="
echo "工作目录: $sample_dir"
echo "输出目录: $output_dir"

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
if [[ ! -f "${sra_id}_1.fastq.gz" || ! -f "${sra_id}_2.fastq.gz" ]]; then
    echo "❌ 错误: 找不到FASTQ文件 ${sra_id}_1.fastq.gz 或 ${sra_id}_2.fastq.gz"
    exit 1
fi

echo "✓ 输入文件验证成功"

# 1. fastp质控 - 智能版本
if ! is_step_done "fastp"; then
    # 检查是否已经有fastp输出文件
    if [[ -f "${sra_id}_1_filtered.fastq.gz" && -f "${sra_id}_2_filtered.fastq.gz" && \
          -f "$output_dir/${sra_id}_fastp_report.html" && -f "$output_dir/${sra_id}_fastp_report.json" ]]; then
        echo "1. fastp质控 - 发现已存在的完整输出文件，跳过运行"
        checkpoint "fastp"
    else
        echo "1. 运行fastp质控..."
        fastp -i "${sra_id}_1.fastq.gz" -I "${sra_id}_2.fastq.gz" \
              -o "${sra_id}_1_filtered.fastq.gz" -O "${sra_id}_2_filtered.fastq.gz" \
              --html "$output_dir/${sra_id}_fastp_report.html" \
              --json "$output_dir/${sra_id}_fastp_report.json" \
              --cut_front --cut_tail \
              --average_qual 30 \
              --n_base_limit 1 \
              --correction \
              --detect_adapter_for_pe \
              --thread $THREADS \
              --compression 6
        
        if [[ -f "${sra_id}_1_filtered.fastq.gz" && -f "${sra_id}_2_filtered.fastq.gz" ]]; then
            checkpoint "fastp"
            echo "✓ fastp质控完成"
        else
            echo "❌ fastp输出文件缺失"
            exit 1
        fi
    fi
else
    echo "1. fastp质控 - 已完成，跳过"
fi

# 2. FastQC质量检查 - 智能版本
if ! is_step_done "fastqc"; then
    # 检查是否已经有FastQC输出文件
    if [[ -f "$output_dir/${sra_id}_1_filtered_fastqc.html" && -f "$output_dir/${sra_id}_2_filtered_fastqc.html" ]]; then
        echo "2. FastQC质量检查 - 发现已存在的报告文件，跳过运行"
        checkpoint "fastqc"
    else
        echo "2. 运行FastQC..."
        fastqc "${sra_id}_1_filtered.fastq.gz" -t $THREADS -o "$output_dir"
        fastqc "${sra_id}_2_filtered.fastq.gz" -t $THREADS -o "$output_dir"
        
        if [[ -f "$output_dir/${sra_id}_1_filtered_fastqc.html" && -f "$output_dir/${sra_id}_2_filtered_fastqc.html" ]]; then
            checkpoint "fastqc"
            echo "✓ FastQC完成"
        else
            echo "❌ FastQC输出文件缺失"
            exit 1
        fi
    fi
else
    echo "2. FastQC质量检查 - 已完成，跳过"
fi

# 3. STAR比对 - 智能版本
if ! is_step_done "star"; then
    echo "3. STAR比对..."
    if [ ! -d "$GENOME_DIR" ]; then
        echo "❌ 错误: 找不到STAR索引目录 $GENOME_DIR"
        exit 1
    fi

    # 检查是否已经有完整的STAR输出
    if [[ -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" && -s "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" ]]; then
        echo "⚠️  发现已存在的完整STAR输出BAM文件，跳过STAR运行"
        checkpoint "star"
    elif [[ -f "$output_dir/${sra_id}_Log.progress.out" ]]; then
        echo "⚠️  发现STAR进度文件，但BAM文件不完整，需要重新运行STAR"
        echo "清理部分输出文件..."
        rm -rf "$output_dir/${sra_id}_"*
        
        # 重新运行STAR
        echo "开始STAR运行..."
        STAR --genomeDir "$GENOME_DIR" \
             --readFilesIn "${sra_id}_1_filtered.fastq.gz" "${sra_id}_2_filtered.fastq.gz" \
             --readFilesCommand zcat \
             --outFileNamePrefix "$output_dir/${sra_id}_" \
             --outSAMtype BAM SortedByCoordinate \
             --limitBAMsortRAM 3000000000 \
             --runThreadN 2 \
             --outBAMsortingThreadN 2 \
             --outSAMattrRGline ID:${sra_id} LB:rnaseq PL:ILLUMINA PU:unit1 SM:${patient_id}_${sample_type}

        if [[ -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" && -s "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" ]]; then
            checkpoint "star"
            echo "✓ STAR比对完成"
        else
            echo "❌ STAR输出BAM文件异常"
            exit 1
        fi
    else
        # 全新运行STAR
        echo "开始全新的STAR运行..."
        STAR --genomeDir "$GENOME_DIR" \
             --readFilesIn "${sra_id}_1_filtered.fastq.gz" "${sra_id}_2_filtered.fastq.gz" \
             --readFilesCommand zcat \
             --outFileNamePrefix "$output_dir/${sra_id}_" \
             --outSAMtype BAM SortedByCoordinate \
             --limitBAMsortRAM 3000000000 \
             --runThreadN 2 \
             --outBAMsortingThreadN 2 \
             --outSAMattrRGline ID:${sra_id} LB:rnaseq PL:ILLUMINA PU:unit1 SM:${patient_id}_${sample_type}

        if [[ -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" && -s "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" ]]; then
            checkpoint "star"
            echo "✓ STAR比对完成"
        else
            echo "❌ STAR输出BAM文件异常"
            exit 1
        fi
    fi
else
    echo "3. STAR比对 - 已完成，跳过"
fi

# 4. 创建BAM索引
if ! is_step_done "bam_index"; then
    echo "4. 创建BAM索引..."
    if [[ ! -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" ]]; then
        echo "❌ 错误: 找不到BAM文件用于索引"
        exit 1
    fi
    
    samtools index "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam"
    
    if [[ -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam.bai" ]]; then
        checkpoint "bam_index"
        echo "✓ BAM索引创建完成"
    else
        echo "❌ BAM索引文件创建失败"
        exit 1
    fi
else
    echo "4. BAM索引创建 - 已完成，跳过"
fi

# 5. Picard去重
if ! is_step_done "picard"; then
    echo "5. Picard标记重复..."
    if [[ ! -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" ]]; then
        echo "❌ 错误: 找不到输入BAM文件"
        exit 1
    fi

    picard MarkDuplicates \
        I="$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" \
        O="$output_dir/${sra_id}_marked_duplicates.bam" \
        M="$output_dir/${sra_id}_marked_dup_metrics.txt" \
        CREATE_INDEX=true

    # 验证Picard输出
    if [[ -f "$output_dir/${sra_id}_marked_duplicates.bam" && -s "$output_dir/${sra_id}_marked_duplicates.bam" ]]; then
        checkpoint "picard"
        echo "✓ Picard去重完成"
        
        # 清理中间BAM文件
        #echo "清理中间BAM文件释放空间..."
        #rm -f "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam" \
        #      "$output_dir/${sra_id}_Aligned.sortedByCoord.out.bam.bai"
    else
        echo "❌ Picard输出文件异常"
        exit 1
    fi
else
    echo "5. Picard去重 - 已完成，跳过"
fi

# 6. 生成统计信息
if ! is_step_done "stats"; then
    echo "6. 生成统计信息..."
    if [[ ! -f "$output_dir/${sra_id}_marked_duplicates.bam" ]]; then
        echo "❌ 错误: 找不到最终BAM文件"
        exit 1
    fi

    samtools flagstat "$output_dir/${sra_id}_marked_duplicates.bam" > "$output_dir/${sra_id}_flagstat.txt"
    samtools idxstats "$output_dir/${sra_id}_marked_duplicates.bam" > "$output_dir/${sra_id}_idxstats.txt"

    # 验证统计文件
    if [[ -f "$output_dir/${sra_id}_flagstat.txt" && -f "$output_dir/${sra_id}_idxstats.txt" ]]; then
        checkpoint "stats"
        echo "✓ 统计信息生成完成"
    else
        echo "❌ 统计文件生成失败"
        exit 1
    fi
else
    echo "6. 统计信息生成 - 已完成，跳过"
fi

# 7. 清理过滤后的FASTQ文件 - 智能版本
if ! is_step_done "cleanup"; then
    echo "清理中间文件..."
    
    # 最终验证：确认所有关键输出文件都存在
    required_files=(
        "$output_dir/${sra_id}_marked_duplicates.bam"
        "$output_dir/${sra_id}_marked_duplicates.bai"
        "$output_dir/${sra_id}_flagstat.txt"
        "$output_dir/${sra_id}_idxstats.txt"
    )
    
    for file in "${required_files[@]}"; do
        if [[ ! -f "$file" ]]; then
            echo "❌ 错误: 关键输出文件缺失: $file"
            echo "⚠️  出于安全考虑，跳过清理步骤"
            exit 1
        fi
    done
    
    echo "✓ 所有关键输出文件验证通过，开始清理..."
    
    # 清理过滤后的文件
    #if [[ -f "${sra_id}_1_filtered.fastq.gz" ]]; then
    #    rm -f "${sra_id}_1_filtered.fastq.gz" "${sra_id}_2_filtered.fastq.gz"
    #    echo "✓ 清理过滤后的FASTQ文件"
    #else
    #    echo "⚠️ 过滤后的FASTQ文件已不存在，跳过清理"
    #fi
    
    # 清理原始下载文件
    if [[ -f "${sra_id}_1.fastq.gz" ]]; then
        rm -f "${sra_id}_1.fastq.gz" "${sra_id}_2.fastq.gz"
        echo "✓ 清理原始FASTQ文件"
    else
        echo "⚠️ 原始FASTQ文件已不存在，跳过清理"
    fi
    
    checkpoint "cleanup"
    echo "✓ 文件清理完成"
else
    echo "文件清理 - 已完成，跳过"
fi
# 最终检查点
checkpoint "pipeline_complete"

# 输出结果摘要
echo "=== 处理完成摘要 ==="
echo "输出文件:"
ls -lh "$output_dir/${sra_id}"*
echo "最终BAM文件大小:"
du -h "$output_dir/${sra_id}_marked_duplicates.bam"

echo "🎉 $patient_id $sample_type RNA样本处理完成！"

# 清理检查点（可选，如果需要重新运行可以注释掉）
# echo "清理检查点文件..."
# rm -rf "$checkpoint_dir"