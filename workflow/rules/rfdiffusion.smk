rule prepare_rfdiffusion_inputs:
    """Turn sensor-swap parts plus structures into junction design inputs.

    For each HK_sensor_swap part with a structure:
      - HAMP domain start from the domtbl (ali_from, the coordinate on the
        SEQUENCE, not on the profile)
      - sensor domain end from the last detected pre-HAMP domain
      - a contig string: A1-{sensor_end}/{min}-{max}/A{hamp_start}-{chain_len}
        (fix the sensor -> design the linker -> fix HAMP and the kinase core)

    Linker length range: one full heptad either side of the natural length,
    floored at 5. Spanning 7 residues in each direction guarantees at least one
    sampleable length congruent to the original mod 7, which is what the phase
    filter (Hatstat 2025) selects on -- a narrower window can exclude every
    in-phase length and leave nothing to keep.
    """
    input:
        # The HAMP sensor-swap parts table, NOT chimera_candidates.tsv. This
        # stage filters for chimera_type == "HK_sensor_swap" and
        # chimera_candidates.tsv contains none: 198 rows, all RR_DBD_swap. So it
        # wrote an empty candidates_for_design.tsv and exited 0 on every run.
        # See rule hamp_swap_parts in rules/chimera.smk.
        candidates="results/chimera_targets/hamp_swap_parts.tsv",
        # ESMFold models of the mined proteins, not AF2 models of their
        # homologs: this stage indexes domtbl coordinates into the structure, so
        # the structure has to BE the protein the domtbl describes. See rule
        # esmfold_hamp_parts in rules/alphafold.smk.
        af2_manifest="results/esmfold_parts/esm_manifest.tsv",
        domtbl="results/domains/hk_reps_domtbl.txt"
    output:
        "results/rfdiffusion/candidates_for_design.tsv"
    params:
        n_candidates=config.get("rfdiffusion_n_candidates", 10),
        anchor=config.get("junction_anchor", "junction"),
        window=config.get("junction_anchor_window", 10)
    conda:
        "../envs/python.yaml"
    shell:
        """
        python {SCRIPTS}/prepare_rfdiffusion.py \
            --candidates {input.candidates} \
            --af2_manifest {input.af2_manifest} \
            --domtbl {input.domtbl} \
            --outdir results/rfdiffusion \
            --n_candidates {params.n_candidates} \
            --anchor {params.anchor} \
            --junction_window {params.window}
        """


# Which backend designs the junction linker.
#
# "remodel" uses RosettaRemodel via PyRosetta: CPU-only, no model weights, and
# it states the heptad-register constraint in a blueprint instead of sampling
# lengths and filtering six sevenths of them away. "rfdiffusion" keeps the
# diffusion path, which needs a GPU and a weights download.
#
# NEITHER is provisioned by --use-conda, and this is the one stage in the
# workflow that cannot be: PyRosetta is not on a public conda channel (it needs
# a licensed channel and credentials), and RFDiffusion is a git checkout plus
# weights. Both read results/rfdiffusion/candidates_for_design.tsv, so the
# upstream structural branch is shared and the choice is only about how the
# linker is built. See the README on what you have to install yourself.
LINKER_DESIGN_BACKEND = config.get("linker_design_backend", "remodel")


rule design_linkers:
    """Junction linker design, backend selected by config.

    Dispatches rather than hardcoding a backend, so the choice is a config edit
    and the two can be compared on the same candidates. Off by default only
    because neither backend can be provisioned (see above), not because it does
    not work: all three length classes -- one heptad short, unchanged, one
    heptad long -- build on a real candidate.

    Two rules govern a Remodel blueprint, and breaking either one is reported as
    a coordinate error rather than as a blueprint complaint, which is why they
    are worth stating here as well as in the script:

      1. The blueprint must carry a line for EVERY residue of the input pose.
         Deleting a residue by leaving it out is invalid and raises
         "Pose::residue(seqpos) out of range".

      2. An inserted residue (`0 x H`) must not sit next to a fixed (`.`) one.
         It has to be interior to the rebuilt segment. Measured on one
         candidate at +7 residues, blueprint 471 lines in every arm:

             inserts at the C-end, against the fixed residue at hamp_start  FAIL
             inserts at the midpoint of the rebuilt linker                  ok
             midpoint, plus one rebuilt residue on each flank               ok
             midpoint, inserted as loop (`0 x L`) rather than helix         ok

         So the secondary-structure letter is not what matters; adjacency to a
         fixed residue is. The same seqpos range error appears either way, so
         this reads as a bad coordinate and costs rounds of checking
         coordinates that were already right.

    write_blueprint therefore splits the reused linker positions and inserts at
    their midpoint, widening the rebuilt segment by one residue on each side
    when the natural linker is too short (1-2 residues) to have an interior.
    """
    input:
        "results/rfdiffusion/candidates_for_design.tsv"
    output:
        directory("results/linker_design/designs/")
    params:
        backend=LINKER_DESIGN_BACKEND,
        n_designs=config.get("linker_n_designs", 5),
        traj_floor=config.get("linker_trajectory_floor", 2),
        heptads=config.get("linker_heptads", 1),
        max_gap=config.get("linker_max_gap", 40),
        # PyRosetta and RFDiffusion both live outside this workflow's conda
        # envs, so these rules shell out to a named env / a checkout path.
        pyrosetta_env=config.get("pyrosetta_env", "pyrosetta_env"),
        rfdiffusion=config.get("rfdiffusion_path", "~/RFdiffusion"),
        partial_T=config.get("rfdiffusion_partial_T", 0.15)
    shell:
        """
        mkdir -p {output}
        if [ "{params.backend}" = "remodel" ]; then
            conda run -n {params.pyrosetta_env} python \
                {SCRIPTS}/remodel_linker_design.py \
                --candidates {input} \
                --outdir     {output} \
                --n-designs  {params.traj_floor} \
                --heptads    {params.heptads} \
                --max-gap    {params.max_gap}
        elif [ "{params.backend}" = "rfdiffusion" ]; then
            python {SCRIPTS}/run_rfdiffusion.py \
                --candidates {input} \
                --rfdiffusion_path {params.rfdiffusion} \
                --n_designs {params.n_designs} \
                --partial_T {params.partial_T} \
                --outdir {output}
        else
            echo "Unknown linker_design_backend: {params.backend}" >&2
            echo "Expected 'remodel' or 'rfdiffusion'." >&2
            exit 1
        fi
        """
