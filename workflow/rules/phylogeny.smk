# HK and RR are aligned and treed SEPARATELY, not merged.
#
# These rules used to align results/representatives/tcs_reps.faa, which is
# `cat hk_reps.faa rr_reps.faa` -- 4,152 histidine kinases (median 563 aa)
# concatenated with 2,303 response regulators (median 239 aa). The two families
# share no alignable core: HK carries HAMP / HisKA / HATPase_c, RR carries REC /
# Trans_reg_C. MAFFT cannot align them to each other, so it placed each family
# in its own column range and returned a 6,455 x 50,048 alignment that is
# 98.93% gaps -- 93x wider than the median sequence it contains, at 1.07%
# occupancy.
#
# FastTree then inferred a tree from that. Measured on this machine: 0.195 s per
# split, 6,453 splits per ML NNI round, 25 rounds -> ~8.7 h, and it was still
# accumulating changes in round 2 when killed after an hour. A tree from 1.07%
# occupancy is not interpretable regardless of how long it runs, so the cost was
# the smaller problem.
#
# Splitting by type makes each alignment close to its own sequence length and
# each tree a statement about one protein family, which is the only thing a
# single tree here can mean.

wildcard_constraints:
    type = "hk|rr"


rule align_sequences:
    """Align cluster representatives of ONE type (not all ~104K sequences)."""
    input:
        "results/representatives/{type}_reps.faa"
    output:
        "results/alignment/{type}_alignment.faa"
    threads: 8
    conda:
        "../envs/mafft.yaml"
    shell:
        "mafft --auto --thread {threads} {input} > {output}"


rule build_tree:
    """FastTree ML tree for ONE protein family."""
    input:
        "results/alignment/{type}_alignment.faa"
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
