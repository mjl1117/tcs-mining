rule download_alphafold_structures:
    """AlphaFold2 structures from EBI for the RR DBD-swap candidates.

    Maps DIAMOND Swiss-Prot best-hit accessions (sp|UniProtID|...) to UniProt
    IDs and fetches the model AlphaFold DB currently serves for each. The file
    version is NOT pinned: the script asks the prediction API which file exists
    and uses the URL it reports. It used to build a model_v4 URL, and AFDB is on
    v6 with v3-v5 retired, so every request 404'd, was reported as "not in AF2
    DB", and no structure was ever downloaded while the stage exited 0.

    B-factor column in an AF2 PDB = per-residue pLDDT, on 0-100.
    pLDDT > 70 over the HAMP helix -> usable for linker analysis.
    pLDDT < 50 over the linker     -> disordered, a design risk.

    Note this reads chimera_candidates.tsv, which on this dataset is 100%
    RR_DBD_swap. The sensor-swap branch has its own rule below, against its own
    table; the two candidate sets share no proteins.
    """
    input:
        "results/chimera_targets/chimera_candidates.tsv"
    output:
        "results/alphafold/af2_manifest.tsv"
    params:
        max_structures=config.get("alphafold_max_structures", 150)
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {SCRIPTS}/download_alphafold.py \
            --chimera_candidates {input} \
            --outdir results/alphafold \
            --max_structures {params.max_structures}
        """


rule download_alphafold_hamp_structures:
    """AF2 structures for the HAMP SENSOR-SWAP parts, not the RR DBD swaps.

    Why a second rule rather than a wider first one: the two candidate sets
    share zero proteins. download_alphafold_structures reads
    chimera_candidates.tsv, which is 100% RR_DBD_swap, so every structure it
    fetched was a response regulator -- while the sensor-swap science, and
    everything the linker design needs, lives in the HAMP table. The structural
    branch was pointed at the one table that cannot contain what it filters for.

    Both rules write PDBs into results/alphafold/ (a UniProt ID names its own
    file, so there is no collision) but each writes its own manifest: one shared
    manifest filename would mean whichever rule ran last silently replaced the
    other's.

    Ranks by n_swap_pairs, not cluster_size. Cluster size over these 419 parts
    runs 1-16 with a median of 1, so a 150-of-419 cut on it is close to
    arbitrary; n_swap_pairs runs 1-95 and measures how many partners a part has,
    which is what makes a structure worth fetching.
    """
    input:
        "results/chimera_targets/hamp_swap_parts.tsv"
    output:
        "results/alphafold/af2_hamp_manifest.tsv"
    params:
        max_structures=config.get("alphafold_hamp_max_structures", 150)
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {SCRIPTS}/download_alphafold.py \
            --chimera_candidates {input} \
            --outdir results/alphafold \
            --manifest_name af2_hamp_manifest.tsv \
            --rank_column n_swap_pairs \
            --max_structures {params.max_structures}
        """


rule esmfold_hamp_parts:
    """Fold the MINED HAMP proteins, so coordinates and structure agree.

    This, not AlphaFold DB, is the structure source for linker design. AFDB
    entries are reached through each protein's DIAMOND best hit, which is a
    HOMOLOG -- 32-65% identity over the design candidates, with length
    differences up to +287 residues. sensor_end / hamp_start are measured on the
    mined sequence, so using them to index a homolog's model mixes two numbering
    systems. Remodel caught it as "Pose::residue(seqpos) out of range"; the
    quieter failure is a junction placed at the wrong residue wherever the
    lengths happen not to collide.

    ESMFold folds the mined sequence, so residue i of the model is residue i of
    the domtbl. ESMFold is the less accurate predictor, and poor over
    membrane-embedded helices in particular, but the design target is the
    sensor->HAMP junction and the kinase core, and correct numbering matters
    more here than absolute model quality.

    The AF2 download rules are kept: those structures are still useful for the
    RR DBD-swap branch, where nothing indexes domtbl coordinates into them.

    One more thing the script handles, because it is invisible otherwise:
    transformers writes ESMFold pLDDT on 0-1, while AF2 and every threshold in
    this workflow assume 0-100. Left unscaled, a maximally confident model
    scores 0.99 and reads as disordered against a "> 70" check -- no error,
    every protein silently failing. It detects the scale by range and rescales.
    """
    input:
        parts="results/chimera_targets/hamp_swap_parts.tsv",
        fasta="results/representatives/hk_reps.faa"
    output:
        "results/esmfold_parts/esm_manifest.tsv"
    params:
        n_proteins=config.get("esmfold_parts_n", 10),
        max_length=config.get("esmfold_max_length", 800),
        # auto is MPS > CUDA > CPU, and a device failure falls back loudly.
        # Do not pin this to cpu.
        device=config.get("esmfold_device", "auto")
    conda:
        "../envs/torch.yaml"
    shell:
        """
        python {SCRIPTS}/esmfold_parts.py \
            --parts       {input.parts} \
            --fasta       {input.fasta} \
            --outdir      results/esmfold_parts \
            --n-proteins  {params.n_proteins} \
            --max-length  {params.max_length} \
            --device      {params.device}
        """
