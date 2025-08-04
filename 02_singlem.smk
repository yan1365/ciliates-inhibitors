import os
import glob
import pandas as pd 


samples = set(f.split("/")[-1].split('/fs/ess/PAS0439/Poorna/Rumen_metagenome/*_1.fq.gz')[0] for f in glob.glob('./*_1.fq.gz'))

rule singlem:
    input:
        r1 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_1.clean.fq.gz",
        r2 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_2.clean.fq.gz",

    output:
        pipe = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/pipe/{sample}.tsv"

    threads:
        16

    conda:
        "singlem"

    shell:
        """
        export SINGLEM_METAPACKAGE_PATH='/fs/ess/PAS0439/inhibitor/db/singlem_db/S5.4.0.GTDB_r226.metapackage_20250331.smpkg.zb'
        singlem pipe -1 {input.r1} -2 {input.r2}  -p {output.pipe} --threads {threads}   \
        """



rule singlem_summarise:
    input:
        expand('/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/pipe/{sample}.tsv', sample=samples)

    output:
        domain = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-domain.tsv",
        phylum = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-phylum.tsv",
        Class = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-class.tsv",
        order = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-order.tsv",
        family = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-family.tsv",
        genus = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-genus.tsv",
        species = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor-species.tsv",


    params:
        path = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/pipe",
        prefix = "/fs/ess/PAS0439/inhibitor/results/reads-based/singlem/Inhibitor"

    conda:
        "singlem"

    shell:
        """
        singlem summarise --input-taxonomic-profile {params.path}/*  --output-species-by-site-relative-abundance-prefix {params.prefix}
        """

taxa_rank = ['domain', 'phylum', 'class', 'order', 'family', 'genus', 'species']
