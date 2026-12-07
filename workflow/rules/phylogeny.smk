# Phylogeny is built from the CONSERVED CATALYTIC CORE of each family, not from
# full-length proteins, and not from HK and RR merged.
#
# Two earlier versions of this stage were wrong in the same way, one layer apart.
#
# 1. Full-length HK + RR together. The families share no alignable core -- HK
#    carries HAMP / HisKA / HATPase_c, RR carries REC / Trans_reg_C -- so MAFFT
#    stacked them: 6,455 x 50,048 columns at 98.93% gaps, 1.07% occupancy.
#    FastTree needed ~8.7 h to infer a tree from that.
#
# 2. Full-length, split by family. Necessary but not sufficient: HK went to
#    38,274 columns at 98.29% gaps, RR to 25,148 at 98.71%. The HK alignment was
#    14.8x wider than its own LONGEST sequence, which means sequences occupied
#    largely non-overlapping column ranges. The remaining divergence is WITHIN
#    each family: two histidine kinases share only their catalytic core, and
#    their sensor domains are unrelated by design -- that variability is the
#    biology this workflow mines.
#
# So align the part that is actually homologous. Measured end to end on HK:
#
#     full-length, joint       6,455 x 50,048    1.07% occupancy    ~8.7 h
#     full-length, split       4,152 x 38,274    1.71% occupancy    ~3.5 h
#     core + occupancy trim    4,090 x    165   86.00% occupancy     44 s
#
# 165 columns against a 174 aa median core, and no sequence dropped by trimming.
#
# Domain coordinates come from Pfam HMMs via `hmmsearch --domtblout`
# (ali_from / ali_to), which rules/domains.smk produces per family. Gene
# Ontology cannot supply them: GO terms annotate a gene product as a whole and
# carry no sequence positions. InterPro maps its entries TO GO, so domains
# produce GO annotations, never the reverse.

# The {type} wildcard is constrained to hk|rr in the Snakefile, before the
# includes, so every rule that uses it gets the constraint regardless of the
# order the rule files are read in.

# The alignable core of each family.
#   HK: HisKA (PF00512, the DHp dimerisation/phosphoacceptor domain) +
#       HATPase_c (PF02518, the catalytic ATP-binding domain). Present in 3,741
#       and 4,073 of 4,152 HK representatives respectively; 4,090 retain a core.
#   RR: Response_reg (PF00072), the receiver domain.
# Overridable in config.yaml for a different marker set. Whatever you put here
# has to be in the profile database the domain search ran against -- with
# pfam_mode: subset that is the accession list in rules/pfam.smk.
CORE_DOMAINS = {
    "hk": config.get("hk_core_domains", "PF00512,PF02518"),
    "rr": config.get("rr_core_domains", "PF00072"),
}


rule extract_core_domains:
    """Excise the conserved core from each representative, dropping the rest."""
    input:
        domtbl="results/domains/{type}_reps_domtbl.txt",
        fasta="results/representatives/{type}_reps.faa"
    output:
        "results/alignment/{type}_core.faa"
    params:
        accessions=lambda wc: CORE_DOMAINS[wc.type]
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {SCRIPTS}/extract_core_domains.py \
            --domtbl     {input.domtbl} \
            --fasta      {input.fasta} \
            --accessions {params.accessions} \
            --output     {output}
        """


rule align_sequences:
    """Align the cores of one family."""
    input:
        "results/alignment/{type}_core.faa"
    output:
        "results/alignment/{type}_core_aligned.faa"
    threads: 8
    conda:
        "../envs/mafft.yaml"
    shell:
        "mafft --auto --thread {threads} {input} > {output}"


rule trim_alignment:
    """Drop sparse insertion columns.

    Progressive alignment over thousands of divergent sequences accumulates
    columns that are real for a handful of sequences and a gap for everyone
    else. On HisKA they were 835 of 900 columns; the remaining 65 are the
    domain. A column present in 2% of taxa supports no split among the other
    98%, so this removes the absence of signal, not signal.
    """
    input:
        "results/alignment/{type}_core_aligned.faa"
    output:
        "results/alignment/{type}_core_trimmed.faa"
    params:
        min_occupancy=config.get("alignment_min_occupancy", 0.5)
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {SCRIPTS}/trim_alignment.py \
            --input          {input} \
            --output         {output} \
            --min-occupancy  {params.min_occupancy}
        """


rule build_tree:
    """FastTree ML tree for one family, from its trimmed core alignment."""
    input:
        "results/alignment/{type}_core_trimmed.faa"
    output:
        "results/phylogeny/{type}_tree.treefile"
    conda:
        "../envs/fasttree.yaml"
    shell:
        """
        mkdir -p results/phylogeny
        FastTree \
            -out {output} \
            {input}
        """
