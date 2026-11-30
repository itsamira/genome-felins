## Script to produce .ml files from bam files 
#!/usr/bin/env bash
ref=$1 
chr=$2
samtools faidx $ref
#first step
for bam in *.bam; do
    sample=${bam%%.*}

    if test -f "$bam.bai"; then
        echo "$bam.bai exists."
    else 
        samtools index $bam -@ 4
    fi

    echo "ANGSD on $bam"    
    /home/USER/Downloads/angsd/angsd -i $bam -ref $ref -anc $ref -dosaf 1 -gl 1 -C 50 -minQ 20 -minmapq 30 -rf $chr -out /home/USER/Documents/Y320/Demo_Large_Predators/angsd/$sample
done

# Requires idx file from above requires greater computer resources
for i in $chr; do
    /home/USER/Downloads/angsd/misc/realSFS -r $i $sample.saf.idx -P 8 -bootstrap 100 >> $sample_est.ml 
done
