### Workflow for including published data
### 1. Download data from NCBI. Prepare using curl sh from https://sra-explorer.info/#

### 2. Merge fastq R1 and R2 if sequences are from same library
# Concatenate each read
for name in *2x100_*.fastq.gz; do
    rnum=${name##*_}
    rnum=${rnum%%.*}

    sample=${name#*_}
    sample=${sample%%_*}

    cat "$name" >>"${sample}_R$rnum.fastq.gz"
done

### 3. Map to reference genome using bwa mem (see Mapping2VCF)

### 4. Merge bams from different library
# Modify RG, ID has to be unique, SM = sample name
perl -e 'print "@RG\\tID:100\\tSM:hs\\tLB:ga\\tPL:Illumina\\n@RG\\tID:454\\tSM:hs\\tLB:454\\tPL:454\\n"' > rg.txt

samtools merge -rh rg.txt merged.bam ga.bam 454.bam

# Modify bam header too
samtools view -H merged.bam | sed "s/ID:[^\t]*\tSM:[^\t]*/ID:NewID\tSM:NewSM/g" | samtools reheader - merged.bam > merged_RG.bam

### 6. Check coverage = mean number of reads covering each position of the reference genome. Should be similar to output from samtools stats
# use -a parameter to get read depth for all positions
samtools depth -a PC14_L001_R1.bam > read_depth.txt
# get average read depth
awk '{sum+=$3;} END {print sum/NR;}' read_depth.txt

# $3 means read depth at each position of chromosome (third column from read_depth.txt)

# NR means total rows in read_depth.txt [total mapped chromosome size (with -a option, you will get whole chromosome 
# size)]

# Atul.bam = 21.3343
# SAMN09809203 = 51.8025

### 7. If coverage too high (> 50x), downsampling bam files to similar coverage to other data.
# Lion ~ 22 - 37 x
# Cheetah ~ 21 ~ 45 x
# -b = bam format
# -q = keep mapping quality > 30
# -s RNG.fraction
samtools view -b -h -q 30 -s 42.6 SAMN09699341.mapped.dedup.sorted.bam -@ 64 > SAMN09699341.downsampled.0.6.bam &

### 8. Do variant calling


# get stats from filtered vcf

for VCF in *.vcf.gz; do
    bcftools stats $VCF -s - > $VCF.stats
    echo $(grep ^PSC $VCF.stats) >> vcf_stats.txt
done


# !done!