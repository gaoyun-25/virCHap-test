#!/bin/bash

main_path="/hdd_data/gaoyun/poly/virus/data/SARS_HAT-24/"
species="SARS_HAT-24"
genomeSzize=29903
ref_name="GCF_009858895.2_ASM985889v3_genomic.fasta"
SRR_ids=(SRR18680774 SRR18680775 SRR18680776 SRR18680779 SRR18680780 SRR18680782)
genomes=(Beta Eta Lambda Omicron Kappa Epsilon)
rawData=$main_path"rawData/"
MappedPath=$rawData"Mapped/"
threads=16
reference=$main_path"reference/"$species"/"$ref_name

[ -d $MappedPath ]| mkdir -p $MappedPath

samtools faidx $reference

# statistic_file=$MappedPath"statisticCovAndnReads.tsv"
# echo -e "read id\taverage depth\tnumber of reads" > $statistic_file
# # 比对
# for SRR_id in ${SRR_ids[@]};do
#     read_file=$rawData$SRR_id".fastq.gz"
#     bam_file=$MappedPath$SRR_id".sorted.bam"
#     minimap2 -ax map-ont -t $threads $reference $read_file | samtools view -bS - | samtools sort - -o $bam_file
#     samtools index $bam_file
#     depth=$(samtools depth -a $bam_file | awk '{sum+=$3} END {print sum/NR}')
#     line_count=$(zcat $read_file | wc -l)
#     read_count=$((line_count / 4))
#     echo -e "$SRR_id\t$depth\t$read_count" >> $statistic_file
# done

# echo -e "totalBases / genomeSize" >> $statistic_file
# for SRR_id in ${SRR_ids[@]};do
#     total_bases=$(zcat $rawData$SRR_id".fastq.gz" | awk 'NR%4==2 {sum+=length($0)} END {print sum}')
#     let depth=$total_bases/$genomeSzize
#     echo -e "$SRR_id\t$depth" >> $statistic_file
# done

# echo -e "each genome; bam" >> $statistic_file
for ((i=0; i<${#SRR_ids[@]}; i++)); do
    read_file=$rawData${SRR_ids[i]}".fastq.gz"
    bam_file=$MappedPath${SRR_ids[i]}".sorted.bam"
    genome_file=$main_path"reference/"$species"/"${genomes[i]}".fasta"
    samtools faidx $genome_file
    minimap2 -ax map-ont -t $threads $genome_file $read_file | samtools view -bS - | samtools sort - -o $bam_file
    samtools index $bam_file
    # depth=$(samtools depth -a $bam_file | awk '{sum+=$3} END {print sum/NR}')
    # line_count=$(zcat $read_file | wc -l)
    # read_count=$((line_count / 4))
    # echo -e "${SRR_ids[i]}\t$depth\t$read_count" >> $statistic_file
done

# statistic_file=$eachMappedPath"statisticCovAndnReads.tsv"
# echo -e "read id\taverage depth\tnumber of reads" > $statistic_file
# # 比对
# for SRR_id in ${SRR_ids[@]};do
#     read_file=$rawData$SRR_id".fastq.gz"
#     bam_file=$eachMappedPath$SRR_id".sorted.bam"
#     # minimap2 -ax map-ont -t $threads $reference $read_file | samtools view -bS - | samtools sort - -o $bam_file
#     # samtools index $bam_file
#     depth=$(samtools depth -a $bam_file | awk '{sum+=$3} END {print sum/NR}')
#     line_count=$(zcat $read_file | wc -l)
#     read_count=$((line_count / 4))
#     echo -e "$SRR_id\t$depth\t$read_count" >> $statistic_file
# done

# for SRR_id in ${SRR_ids[@]};do
#     read_file=$rawData$SRR_id".fastq.gz"
#     output_file=$eachMappedPath$SRR_id"_filtered.fastq.gz"
#     bioawk -cfastx 'length($seq) >= 800 && length($seq) <= 7000 {print "@"$name"\n"$seq"\n+\n"$qual}' "$read_file" | gzip > "$output_file"
#     echo "已完成: $read_file -> $output_file"

# done


# echo -e "each genome; bam" >> $statistic_file
# for ((i=0; i<${#SRR_ids[@]}; i++)); do
#     read_file=$rawData${SRR_ids[i]}".fastq.gz"
#     bam_file=$eachMappedPath${SRR_ids[i]}".sorted.bam"
#     genome_file=$main_path"reference/norovirus/"${genomes[i]}".fasta"
#     samtools faidx $genome_file
#     minimap2 -ax map-ont -t $threads $genome_file $read_file | samtools view -bS - | samtools sort - -o $bam_file
#     samtools index $bam_file
#     depth=$(samtools depth -a $bam_file | awk '{sum+=$3} END {print sum/NR}')
#     line_count=$(zcat $read_file | wc -l)
#     read_count=$((line_count / 4))
#     echo -e "${SRR_ids[i]}\t$depth\t$read_count" >> $statistic_file
# done



# statistic_file=$eachMappedPath"statisticCovAndnReads.tsv"
# echo -e "read id\taverage depth\tnumber of reads" > $statistic_file
# # 比对
# for SRR_id in ${SRR_ids[@]};do
#     read_file=$eachMappedPath$SRR_id"_filtered.fastq.gz"
#     bam_file=$eachMappedPath$SRR_id".sorted.bam"
#     minimap2 -ax map-ont -t $threads $reference $read_file | samtools view -bS - | samtools sort - -o $bam_file
#     samtools index $bam_file
#     depth=$(samtools depth -a $bam_file | awk '{sum+=$3} END {print sum/NR}')
#     line_count=$(zcat $read_file | wc -l)
#     read_count=$((line_count / 4))
#     echo -e "$SRR_id\t$depth\t$read_count" >> $statistic_file
# done

# echo -e "totalBases / genomeSize" >> $statistic_file
# for SRR_id in ${SRR_ids[@]};do

#     total_bases=$(zcat $eachMappedPath$SRR_id"_filtered.fastq.gz" | awk 'NR%4==2 {sum+=length($0)} END {print sum}')
#     let depth=$total_bases/7551
#     echo -e "$SRR_id\t$depth" >> $statistic_file
# done

# SRR_ids=(SRR13951160 SRR13951165 SRR13951181 SRR13951184 SRR13951185 SRR13951186 SRR15525305)
# fixID="SRR13951181"
# target_depth=(720 4050 106 900 1620 450 1170)
# genome_size=7551

# echo -e "totalBases / genomeSize" >> $statistic_file
# for ((i=0; i<${#SRR_ids[@]}; i++)); do
#     # echo ${array[i]}
#     if [[ "${SRR_ids[i]}" != "$fixID" ]];then
#         read_file=$eachMappedPath${SRR_ids[i]}"_filtered.fastq.gz"
#         output_fastq_gz=$eachMappedPath${SRR_ids[i]}".fastq.gz"
#         # 计算需要的采样比例
#         # 先获取原始数据量（碱基数）
#         total_bases=$(zcat "$read_file" | awk 'NR%4==2{sum += length($0)} END{print sum}')
#         total_reads=$(zcat "$read_file" | awk 'END{print NR/4}')
#         current_depth=$(echo "$total_bases / $genome_size" | bc -l)
#         sampling_fraction=$(echo "${target_depth[i]} / $current_depth" | bc -l)
#         # 确保采样比例不超过1
#         if (( $(echo "$sampling_fraction > 1" | bc -l) )); then
#             echo "警告：目标深度高于当前深度，无法达到要求"
#             sampling_fraction=1
#         fi
#         # 使用 seqtk 进行采样
#         seqtk sample "$read_file" "$sampling_fraction" | gzip > "$output_fastq_gz"

#         echo "采样完成！输出文件: $output_fastq_gz"
#     fi
# done

# echo -e "after sampling; bam" >> $statistic_file
# for SRR_id in ${SRR_ids[@]};do
#     read_file=$eachMappedPath$SRR_id".fastq.gz"
#     bam_file=$eachMappedPath$SRR_id".sorted.bam"
#     minimap2 -ax map-ont -t $threads $reference $read_file | samtools view -bS - | samtools sort - -o $bam_file
#     samtools index $bam_file
#     depth=$(samtools depth -a $bam_file | awk '{sum+=$3} END {print sum/NR}')
#     line_count=$(zcat $read_file | wc -l)
#     read_count=$((line_count / 4))
#     echo -e "$SRR_id\t$depth\t$read_count" >> $statistic_file
# done

# echo -e "totalBases / genomeSize" >> $statistic_file
# for SRR_id in ${SRR_ids[@]};do
#     total_bases=$(zcat $eachMappedPath$SRR_id".fastq.gz" | awk 'NR%4==2 {sum+=length($0)} END {print sum}')
#     depth=$(echo "$total_bases / 7551" | bc -l)
#     echo -e "$SRR_id\t$depth" >> $statistic_file
# done


