# The old Stage 7 rules (extract_promoters, merge_promoters, find_motifs) were
# removed here. They extracted 200-250 bp upstream of RR GENES -- sigma70 sites
# controlling TCS expression -- which are NOT the output promoters that RR DBDs
# bind, so any circuit designed from their motifs was designed from the wrong
# sequence. The reasoning is kept in Bug #15 of PIPELINE_DOCS.md; only the code
# is gone.
#
# They were marked _DEPRECATED and described as "excluded from rule all", but
# that was never true: rule all targeted results/promoters/meme.html, which
# only find_motifs produced. So 201 of 621 jobs in a full run were spent
# recomputing an analysis the project had already judged invalid, and nothing
# downstream read the result -- meme.html's only consumer was rule all itself.
# A marker in a comment does not remove a rule from the DAG; removing the
# target does.
#
# Superseded by fetch_promoters below, which retrieves the characterized output
# promoters that RR DBDs actually bind.

# ── Characterized output promoter pipeline (Stage 20) ───────────────────────

rule fetch_promoters:
    """Download 300 bp upstream sequences for characterized TCS output promoters.

    Uses NCBI Entrez (gbwithparts) to fetch sequences from source genomes.
    Skips CheY (no DNA binding domain), non-recommended, and entries with
    no annotated gene name.

    Requires internet access and ncbi_email set in config.yaml.
    PthsA (Shewanella woodyi thiosulfate promoter) must be retrieved manually
    from Daeffler & Tabor 2017 (PMID 28373240) supplementary materials.
    """
    input:
        "data/reference/characterized_promoters.tsv"
    output:
        directory("data/reference/promoter_sequences")
    params:
        email=config.get("ncbi_email", "user@example.com"),
        upstream_bp=config.get("promoter_upstream_bp", 300)
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {SCRIPTS}/fetch_promoter_sequences.py \
            --promoters {input} \
            --outdir {output} \
            --upstream_bp {params.upstream_bp} \
            --email {params.email}
        """
