## using samtools cov

input="/media/$USER/Transcend_AA/Cheetah/cheetah_cheetah/bam/C18020.mapped.dedup.sorted.bam"

# Create bam index
samtools index $input
# 
samtools coverage $input > C18020.cheetah_samcov.txt