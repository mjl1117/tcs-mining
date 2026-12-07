rule hmmsearch_domains:
    input:
        # The profile DB is a declared input, not just a string in the shell
        # block: without it snakemake cannot see that the search depends on the
        # HMMs, so swapping or rebuilding data/pfam_tcs.hmm reruns nothing and
        # the stage reports success against stale tables.
        faa="data/genomes/{genome}/proteins.faa",
        hmm=PFAM_DB

    output:
        "results/domains/{genome}.tbl"

    # 2, not 4, and --cpu is now explicit. Measured on this machine against
    # data/pfam_tcs.hmm (53,275 profiles) on a median 3,652-protein proteome:
    # --cpu 2 = 291s, --cpu 8 = 294s, a 0.99x speedup. user time stayed at
    # ~465s in both arms, so HMMER used ~1.6 cores either way -- the bottleneck
    # is streaming and parsing the 3.4 GB profile DB, not the per-model work.
    #
    # So extra threads buy nothing, while `threads: 4` cost real throughput:
    # snakemake reserves slots per job, so -j 14 ran floor(14/4)=3 concurrent
    # jobs instead of 7. Measured at -j 7: 82% scaling efficiency, 1.22x
    # per-job slowdown, 71.8 genomes/h -> 2.8 h for 199 genomes, against 5.4 h
    # at 3 concurrent. The full 199-genome run then took 3:04:41 at -j 14,
    # 10% over that projection. Raise this only with a measurement that
    # justifies it.
    threads: 2

    conda:
        "../envs/hmmer.yaml"
    shell:
        """
        hmmsearch \
            --cpu {threads} \
            --tblout {output} \
            {input.hmm} \
            {input.faa}
        """


rule reps_domtbl:
    """Per-domain coordinates for one family's cluster representatives.

    --domtblout, not --tblout: per-DOMAIN hits carrying ali_from / ali_to, the
    residue range of each domain instance on the sequence. Three consumers need
    coordinates rather than a presence call:

      1. phylogeny — excise each family's conserved catalytic core, so the
         alignment covers the homologous part and nothing else
         (rules/phylogeny.smk)
      2. HAMP boundary extraction — linker phase scoring and heptad register
         (rules/deepcoil.smk, rules/chimera.smk)
      3. the tcschimera hand-off — HAMP coordinates per part, with provenance
         (rules/handoff.smk)

    Was hmmsearch_hk_reps_domtbl, HK only. Generalised over {type} because the
    phylogeny stage needs an RR arm too, and the two searches differ in nothing
    but their input FASTA.

    Runs on the cluster representatives, not every protein in every genome.
    """
    input:
        faa="results/representatives/{type}_reps.faa",
        hmm=PFAM_DB
    output:
        "results/domains/{type}_reps_domtbl.txt"
    threads: 8
    conda:
        "../envs/hmmer.yaml"
    shell:
        "hmmsearch --domtblout {output} --cpu {threads} {input.hmm} {input.faa} > /dev/null"