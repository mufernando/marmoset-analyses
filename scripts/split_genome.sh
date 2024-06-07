#!/bin/bash

if [ "$#" -lt 3 ] || [ "$#" -gt 4 ]; then
    echo "Usage: $0 <chunk_size> <fai_file> <out_prefix> [<size_threshold>]"
    exit 1
fi

S=$1
fai_file=$2
out_prefix=$3
size_threshold=${4:-5000000}  # Default threshold is 5000000 if not provided


while IFS=$'\t' read -r chr size rest; do
    # Skip chromosomes smaller than the threshold
    if [ "$size" -lt "$size_threshold" ]; then
        continue
    fi


    start=0
    chunk_number=0


    while [ $start -lt $size ]; do
        end=$((start + S))
        if [ $end -gt $size ]; then
            end=$size
        fi
    
        bed_file="${out_prefix}${chr}_${chunk_number}.bed"
        
        echo -e "$chr\t$start\t$end" > "$bed_file"
        
        start=$end
        chunk_number=$((chunk_number + 1))
    done
done < "$fai_file"
