import os
import glob
import pandas as pd 


samples = set(f.split("/")[-1].split('/fs/ess/PAS0439/Poorna/Rumen_metagenome/*_1.fq.gz')[0] for f in glob.glob('./*_1.fq.gz'))

rule fastp:
    input:
        r1 = "/fs/ess/PAS0439/Poorna/Rumen_metagenome/{sample}_1.fq.gz",
        r2 = "/fs/ess/PAS0439/Poorna/Rumen_metagenome/{sample}_2.fq.gz",

    output:
        r1 = "/fs/ess/PAS0439/inhibitor/clean_reads/{sample}_1.clean.fq.gz",
        r2 = "/fs/ess/PAS0439/inhibitor/clean_reads/{sample}_2.clean.fq.gz",

    conda:
        "fastp"

    shell:
        """
        fastp \
        -i {input.r1} \
        -I {input.r2} \
        -o {output.r1} \
        -O {output.r2}
        """
        


rule bt2:
    input:
        r1 = "/fs/ess/PAS0439/inhibitor/clean_reads/{sample}_1.clean.fq.gz",
        r2 = "/fs/ess/PAS0439/inhibitor/clean_reads/{sample}_2.clean.fq.gz",

    params:
        sam_temp = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_host.sam",
        un_base = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_trim_clean.fastq",
        out1 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_trim_clean.1.fastq",
        out2 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_trim_clean.2.fastq",
        host_index = "/fs/ess/PAS0439/inhibitor/db/GCA_002263795.4_ARS-UCD2.0_genomic.index", 
    
    output:
        r1 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_1.clean.fq.gz",
        r2 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_2.clean.fq.gz",

    threads:
        24 

    shell:
        """
        bowtie2 \
          --np 0 \
          --very-sensitive \
          --ignore-quals \
          --rdg 6,6 \
          --rfg 6,6 \
          --score-min L,0,-0.3 \
          -X 1000 \
          -x {params.host_index} \
          -1 {input.r1} \
          -2 {input.r2} \
          --threads {threads} \
          --un-conc-gz {params.un_base} \
          -S {params.sam_temp}

        mv {params.out1} {output.r1}
        mv {params.out2} {output.r2}

        rm -f {params.sam_temp}
        """

