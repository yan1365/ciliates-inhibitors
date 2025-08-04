import pandas as pd
import glob
from functools import reduce

samples = set(f.split("/")[-1].split('_1.clean.fq.gz')[0] for f in glob.glob('/fs/ess/PAS0439/inhibitor/host_removed/*_1.clean.fq.gz'))


rule sketch_ciliates:
    input:
        glob.glob('/fs/ess/PAS0439/MING/databases/ciliates_SAGs/ref_species/*.fa'),
        metadata = "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/ref_ciliates.csv"

    output:
        "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/ref_ciliates.zip"

    shell:
        """
        sourmash scripts manysketch {input.metadata} -o {output}
        """

rule sketch_sample:
    input:
        r1 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_1.clean.fq.gz",
        r2 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_2.clean.fq.gz",

    output:
        "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/sketch/{sample}.zip"

    params:
        "{sample}"

    shell:
        """
        sourmash sketch dna -p k=31,scaled=100 {input.r1} {input.r2} --name {params} -o {output}
        """


rule compute:
    input:
        r1 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_1.clean.fq.gz",
        r2 = "/fs/ess/PAS0439/inhibitor/host_removed/{sample}_2.clean.fq.gz",

    output:
        "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/compute/{sample}.sig"

    params:
        "{sample}"

    shell:
        """
        sourmash compute --dna --track-abundance -k 31 --scaled 100 {input.r1} {input.r2} --merge {params} -o {output}
        """

rule gather:
    input:
        sample = "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/sketch/{sample}.zip",
        ref = "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/ref_ciliates.zip"

    output:
        "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/gather/{sample}.csv"

    conda:
        "smash"

    shell:
        """
        sourmash gather {input.sample} {input.ref} -o {output}
        """

rule gather_abundance:
    input:
        sample = "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/compute/{sample}.sig",
        ref = "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/ref_ciliates.zip"

    output:
        "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/gather_abundance/{sample}.csv"

    conda:
        "smash"

    shell:
        """
        sourmash gather {input.sample} {input.ref} -o {output}
        """

rule summarize_gather:
    input:
        expand('/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/gather_abundance/{sample}.csv', sample = samples)

    output:
        "/fs/ess/PAS0439/inhibitor/results/reads-based/sourmash/ciliates_abundance.csv"

    run:
        df_list = []
        for f in input:
            df = pd.read_csv(f)[['average_abund', 'name', 'query_name']]
            sample = df.query_name.to_list()[0]
            df = df[['average_abund', 'name']]
            df.rename(columns = {'average_abund':sample}, inplace = True)
            df_list.append(df)

        df_merged = reduce(lambda left, right: pd.merge(left, right, on='name', how='outer'), df_list)
        df_merged = df_merged.rename(columns  = {'name':'species'})
        df_merged.species = df_merged.species.str.split('.SAG', expand = True)[0]
        df_merged.species = df_merged.species.str.replace('.', ' ')
        df_merged = df_merged.fillna(0)
        df_final = df_merged[['species', '3MP1', '3MP2', '3MP3', 'C101', 'C102', 'C103', 'C11',
        'C12', 'C13', 'C201', 'C202', 'C203','C21', 'C22', 'C23',
        'E01', 'E02', 'E03', 'L01', 'L02', 'L03', 'S01', 'S02',
        'S03', 'UK03', 'Uk01', 'Uk02']]
        

        # Convert to relative abundance by dividing each column by its sum
        df_final.set_index('species', inplace=True)
        df_rel = df_final.div(df_final.sum(axis=0), axis=1) * 100
        df_rel.reset_index().to_csv(output[0], index = False)