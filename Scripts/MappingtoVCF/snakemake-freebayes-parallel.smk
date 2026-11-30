## A simple example snakemake .smk file for parallelising freebayes
## Uses a fasta_generate_regions to split the genome into regions of equal size based on the .fai index
## As snakemake automatically moves each cpu core to the next genome chunk, this works out faster
## than the freebayes-parallel wrapper.
## This .smk file assumes we have a list of the bam files called bam.list (which includes the path to bam files)
## This .smk file splits the genome by chromosome, which of course, is not necessary.
## One will want to edit the paths (for example, the path to bam files)


# these parameters should usually be stored in the snakemake configuration file (config.yaml) and accessed e.g. config['ref']
samples = ['aciJub1_HiC_C18020', 'aciJub1_HiC_C18021', 'aciJub1_HiC_C18022', 'aciJub1_HiC_C18036']
reference = "PSMC_c/ref/aciJub1_HiC.fna"
chroms = ['HiC_scaffold_1','HiC_scaffold_2','HiC_scaffold_3', 'HiC_scaffold_4', 'HiC_scaffold_5', 'HiC_scaffold_6', 'HiC_scaffold_7', 'HiC_scaffold_8', 'HiC_scaffold_9', 'HiC_scaffold_10', 'HiC_scaffold_11', 'HiC_scaffold_12', 'HiC_scaffold_13', 'HiC_scaffold_14', 'HiC_scaffold_15', 'HiC_scaffold_16', 'HiC_scaffold_17', 'HiC_scaffold_18', 'HiC_scaffold_19']
nchunks = 9

bamlist = "bam.list"
chunks = list(range(1,nchunks+1))

rule all:
    input: expand("PSMC_c/Result/freebayes/variants.{chrom}.vcf", chrom=chroms)
        
rule GenomeIndex:
    input:
        ref = reference
    output:
        idx = reference + ".fai"
    log: 
        "logs/GenomeIndex.log"
    wrapper: 
        "v0.69.0/bio/samtools/faidx"


rule GenerateFreebayesRegions:
    input:
        ref_idx = reference,
        index = reference + ".fai",
        bams = expand("PSMC_c/sorted_reads/{sample}.bam", sample=samples)
    output:
        regions = expand("PSMC_c/regions/genome.{chrom}.region.{i}.bed", chrom=chroms, i = chunks)
    log:
        "PSMC_c/logs/GenerateFreebayesRegions.log"
    params:
        chroms = chroms,
        chunks = nchunks
    conda:
        "freebayes-env.yaml"
    script:
        # "../scripts/GenerateFreebayesRegions.R" # This is located in the scripts/ directory of freebayes
        "/fasta_generate_regions.py --chunks --chromosome {params.chroms} --bed PSMC_c/regions/genome {input.index} {params.chunks}"


rule VariantCallingFreebayes:
    input:
        bams = expand("PSMC_c/sorted_reads/{sample}.bam", sample=samples),
        index = expand("PSMC_c/sorted_reads/{sample}.bam.bai", sample=samples),
        ref = reference,
        samples = bamlist,
        regions = "PSMC_c/regions/genome.{chrom}.region.{i}.bed"
    output:
        temp("PSMC_c/Result/freebayes/{chrom}/variants.{i}.vcf")
    log:
        "PSMC_c/logs/VariantCallingFreebayes/{chrom}.{i}.log"
    conda:
        "envs/freebayes-env.yaml"
    threads:8
    shell:	"freebayes -f {input.ref} -t {input.regions} -L {input.samples} > {output} 2> {log}"


rule ConcatVCFs:
    input:
        calls = expand("PSMC_c/Result/freebayes/{{chrom}}/variants.{i}.vcf", i=chunks)
    output:
        "PSMC_c/Result/freebayes/variants.{chrom}.vcf"
    log:
        "PSMC_c/logs/ConcatVCFs/{chrom}.log"
    conda:
        "envs/freebayes-env.yaml"
    threads:8
    shell:  
        "bcftools concat {input.calls} | vcfuniq > {output} 2> {log}"