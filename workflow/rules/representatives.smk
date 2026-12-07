rule extract_hk_reps:
    """One representative HK sequence per MMseqs2 cluster (2,048 seqs)."""
    input:
        clusters="results/clusters/hk_clusters/clusters.tsv",
        fasta="results/hk_sequences.faa"
    output:
        "results/representatives/hk_reps.faa"
    conda:
        "../envs/python.yaml"
    shell:
        "python {SCRIPTS}/extract_cluster_reps.py --clusters {input.clusters} --fasta {input.fasta} --output {output}"


rule extract_rr_reps:
    """One representative RR sequence per MMseqs2 cluster (871 seqs)."""
    input:
        clusters="results/clusters/rr_clusters/clusters.tsv",
        fasta="results/rr_sequences.faa"
    output:
        "results/representatives/rr_reps.faa"
    conda:
        "../envs/python.yaml"
    shell:
        "python {SCRIPTS}/extract_cluster_reps.py --clusters {input.clusters} --fasta {input.fasta} --output {output}"


# merge_reps was removed here. It was `cat hk_reps.faa rr_reps.faa >
# tcs_reps.faa`, described as "combine HK and RR representatives for joint
# phylogenetic analysis". Its only consumer was the joint alignment, which is
# gone: HK and RR share no alignable core, so merging them produced a 98.93%-gap
# alignment and an uninterpretable tree. phylogeny.smk now aligns and trees each
# family separately from hk_reps.faa / rr_reps.faa directly, so nothing needs
# the concatenation.
