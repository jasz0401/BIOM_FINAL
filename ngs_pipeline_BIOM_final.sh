#!/bin/bash  
#tell the computer ot run this script with Bash - I used Bash because I adpated this script from an existing pipeline I usually use to trim amplicon sequencing reads, see the README for more details. 

#created on 12-08-2026
#author: Jasmine (Jingtian) Zhang

set -euo pipefail #turn on safety checks

#configuration 
ref="pcsk9_amplicon.fa" # specify the reference FASTA file used for this analysis, change if changing dataset
threads=8 #adjust for your system, this is the setting I used for my other amplicon sequencing reads so I kept it for this adapted pipeline
trim_opts="--fastqc" #trimming option, this ask Trim Galore to make quality report after trimming
bwa_opts="" #use BWA's usual setting

#guide label positions="A4 A6 A13 A16 A17" which correspond to the below actual position in the reference genome
positions="79 77 70 67 66" #positions in the reference genome that pair with the five adenines in the guide RNA
#all are possible positions that could get edited, but realistically only the A4 and A6 willg get edited because the base editors has a narrow editing window. 
#A13, A16, and A17 are included as controls to compare background editing

#prepare reference 
echo ">>> Indexing reference..."

if [ ! -f "${ref}.bwt" ];  then #check for the presence of BWA index files end in .btw 
    bwa index "$ref" #if missing, bwa index build the BWA index
fi

if [ ! -f "${ref}.fai" ]; then #check for the presence of FASTA files ending in .fai
    samtools faidx "$ref" #if missing, samtools faidx makes the FASTA index
fi

#processing paired FASTQ files 
for r1 in *_1.fastq.gz; do #go through any files whose names end in _1.fastq.gz one at a time
    r2=${r1/_1.fastq.gz/_2.fastq.gz} #Build the expected R2 filename from the R1 filename
    sample=$(basename "$r1" | sed 's/_1.fastq.gz//') #remove the extra "-1.fastq.gz" and save as SRA sample ID.
    
    if [ ! -f "$r2" ]; then #check for R2 files
        echo "WARNING: no R2 found for $r1, skipping..." 
        continue
    fi 
    
    echo ">>> Processing sample: $sample" #show which sample is being processed. 

#1 trim reads
    echo " Trimming..." #print the process
    trim_galore $trim_opts --paired "$r1" "$r2" #trim R1 and R2 using trim galore, run fastQC on the trimmed reads. 
    
    trimmed_r1=$(ls ${sample}_1*_val_1.fq.gz) #find and save trimmed R1 filename 
    trimmed_r2=$(ls ${sample}_2*_val_2.fq.gz) # same thing as above but for R2
#check to makesure trimmed files for both R1 and R2 are present    
    if [ ! -f "$trimmed_r1" ] || [ ! -f "$trimmed_r2" ]; then 
        echo "ERROR: Trimmed files for $sample not found!"
        exit 1 #stopped the script if it is
        
    fi
    
#2 align
    echo " Aligning..."
    bwa mem $bwa_opts -t $threads "$ref" "$trimmed_r1" "$trimmed_r2" \
        | samtools view -bS - > "${sample}.bam" #align the trimmed R1 and R2 reads to the reference, save the read alignment in BAM files
        
#3 sort
    echo " Sorting..."
    samtools sort -@ $threads -o "${sample}.sorted.bam" "${sample}.bam" # put the alignment in reference order and save the sorted bam files. 
    rm "${sample}.bam" #remove the orignal bam files, only keep the sorted bam files. 
    
#4 index
    samtools index "${sample}.sorted.bam" #index the sorted bam files so that given reads at each position can be easily find. 
    
#5 generate pileup
    echo " Generating pileup..."
    samtools mpileup -d 100000 -Q 20 -f "$ref" "${sample}.sorted.bam" > "${sample}.pileup" #save the bases obseved at each reference position in a pileup file. 
    
    echo ">>> Finished sample: $sample"
done #move to the next sample. 

# 6. count edits 
#this part is writte using what I learned in lecture and added it to the Bash script I normally use for amplicon sequencing analysis

echo ">>> Counting edits..."

echo -e "sample\tposition\tedited\tmatched" > edit_counts.tsv #set up the result table with four colomns 

#go through the pile up files one at a time
for f in *.pileup; do 
    sample=$(basename "$f" .pileup) #extract the sample SRA name from the pileup filename. 

#find the corresponding row in the pileup file for this target position - copy the read bases and symbols from column 5 - remove the read start marker and the character after it - remove read end markers - count both lower and upper case C as edited base - count dots and commas as matches - make a new result row for this sample and position  - add this row to the count table    
    for p in $positions; do #check target position in this sample
        awk -v s="$sample" -v p="$p" '$2==p {  
            b=$5
            gsub(/\^./, "", b)
            gsub(/\$/, "", b)
            edited=gsub(/[Cc]/, "", b)
            matched=gsub(/[.,]/, "", b)
            print s "\t" p "\t" edited "\t" matched
        }' "$f" >> edit_counts.tsv 

     done
done

echo "Pipeline complete, next run ABE_editing_analysis.R"