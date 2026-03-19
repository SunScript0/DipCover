#!/bin/bash

# Required modules
module load fastqc
module load trimgalore
module load cutadapt
module load bowtie2
module load samtools
module load bedtools

# Initialize options
file=""
fname=""
genome=""
outpath=""
threads=1

# Collect options
while getopts "f:n:g:c:o:" option; do
	case $option in
		f) file="$OPTARG";;
		n) fname="$OPTARG";;
		g) genome="$OPTARG";;
		c) threads=$OPTARG;;
		o) outpath="$OPTARG";;
		\?) # Invalid option
			echo "Error: Invalid option"
			exit;;
	esac
done

# Check that required options were passed
if [[ -z $file ]]; then
	echo "Read file unspecified"
	exit 22
elif [[ -z $fname ]]; then
	echo "File name unspecified"
	exit 22
elif [[ -z $genome ]]; then
	echo "Genome unspecified"
	exit 22
elif [[ -z $outpath ]]; then
	echo "Output path unspecified"
	exit 22
fi

# Actual execution
cd $outpath

echo "File: $file"
echo "Name: $fname"
echo "Genome: $genome"
date

mkdir -p 01_raw_fastqc_reports
fastqc -v
fastqc $file --outdir=./01_raw_fastqc_reports --threads=$threads

mkdir -p 02_trimmed_fastq
echo "TrimGalore version:"
trim_galore -v
trim_galore --output_dir ./02_trimmed_fastq $file --basename "${fname}"

mkdir -p 03_trimmed_fastqc_reports
fastqc "./02_trimmed_fastq/${fname}_trimmed.fq.gz" --outdir=./03_trimmed_fastqc_reports --threads=$threads

mkdir -p 08_mapped
echo "Bowtie2 " $(bowtie2 --version | head -n 1)
# <!> -k 50 or more if index contains multiple references per rRNA species, otherwise 1
bowtie2 --very-sensitive --end-to-end -k 1 -p $threads -x $genome -U "./02_trimmed_fastq/${fname}_trimmed.fq.gz" \
| samtools view -u - | samtools sort -o "./08_mapped/${fname}.bam" -
samtools index "./08_mapped/${fname}.bam"

mkdir -p 09_coverage
bedtools bamtobed -cigar -i "./08_mapped/${fname}.bam" > "./09_coverage/${fname}.bed"
bedtools flank -i "./09_coverage/${fname}.bed" -g $genome.fa.fai -s -l 1 -r 0 > "./09_coverage/${fname}_5p.bed"
bedtools flank -i "./09_coverage/${fname}.bed" -g $genome.fa.fai -s -l 0 -r 1 > "./09_coverage/${fname}_3p.bed"

# Fragment coverage
bedtools genomecov -i "./09_coverage/${fname}.bed" -g $genome.fa.fai -d > "./09_coverage/${fname}.hist"
bedtools genomecov -i "./09_coverage/${fname}.bed" -g $genome.fa.fai -bg > "./09_coverage/${fname}.bedgraph"
# # 5' ends coverage
bedtools genomecov -i "./09_coverage/${fname}_5p.bed" -g $genome.fa.fai -d > "./09_coverage/${fname}_5p.hist"
bedtools genomecov -i "./09_coverage/${fname}_5p.bed" -g $genome.fa.fai -bg > "./09_coverage/${fname}_5p.bedgraph"
# 3' ends coverage
bedtools genomecov -i "./09_coverage/${fname}_3p.bed" -g $genome.fa.fai -d > "./09_coverage/${fname}_3p.hist"
bedtools genomecov -i "./09_coverage/${fname}_3p.bed" -g $genome.fa.fai -bg > "./09_coverage/${fname}_3p.bedgraph"


date