#!/bin/bash
# Job settings
partition="standard"
max_time="1:00:00" # 4h good
cores=2 # 2 cores good
mem="20G" #20G good

# File list
files="$(find ../pipeline_out/human/00_fastq -name "*.gz")"


echo "$files"
# exit

# Script settings
script="./map.sh"
outpath="../pipeline_out/human"

genome="../references/human2/human2"

cd $outpath
mkdir -p B_mapping_logs

for f in $files
do
	fname=$(basename $f | sed "s/\.fastq.gz//")
	logf="./B_mapping_logs/$(date +%Y-%m-%d)_$fname.txt"
	sbatch --partition=$partition --time=$max_time -c $cores --mem=$mem --output=$logf --open-mode=append $script -f "$f" -n "$fname" -g $genome -c $cores -o "$outpath"
	sleep 0.2
done