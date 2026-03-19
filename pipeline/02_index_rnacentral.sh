#!/bin/sh
#SBATCH --partition=debug --time=1:00:00 -c 1 --mem=40G --output=index_human_rRNA.log

module load bowtie2
module load samtools

cd ../references

samtools faidx Homo-sapiens2.fa

cd human2
bowtie2-build ../Homo-sapiens2.fa human2
cd ..

cp Homo-sapiens2.fa.fai ./human2/human2.fa.fai