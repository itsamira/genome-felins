#!/bin/bash
# generic submission file to configure for SGE
# Beginning of SGE Options (all options begin with '#$')
# Define shell to use for this job (/bin/sh here)
#$ -S /bin/sh
# Job name
#$ -N map_lion_tigerref
# Using current working directory (otherwise, you will have to use '#$ wd /path/to/run')
#$ -cwd
# job time limits (h_rt is required [s_rt == software time limit / h_rt == hardware time limit])
# time limit on small.q is 10:00:00
#$ -l mem_free=8G
# choose to run on a specific queue
# (qconf -sql (to list queues) qconf -sq queue_name (to print informations on this queue))
#$ -q mem.q

# Get a mail when the job begins, ends or is suspended
# Redirects the standard output to the named file.
#$ -o simplemapping.out
#$ -e simplemapping.err
# merge standard and error outputs
#$ -j y
# choose a parallel environment and run on 60 slots (use $PE_HOSTFILE)
#$ -V
# other interesting options : -t n (for n tasks array), -sync y (to wait until job is finished),
#$ -t 1-2:2
# -v PATH (to export only PATH variable))
# ...

## for more informations "man qsub"

## Data
ref="Data/tiger/*.fna"
reads=$(awk "NR==$SGE_TASK_ID" Data/lion/read_files.txt)
## mapping
rg=r"@RG\tID:reads\tSM:reads"

(bwa mem -R $rg -t 8 "$reads"_R1.fastq.gz "$reads"_R2.fastq.gz | samtools view -Sb - > $reads.bam ) 2> $reads.map.log

(samtools sort -T $reads.bam -O bam $reads.bam > $reads.sorted.bam) 2> $reads.sort.log

samtools index $reads.bam



