"""The hand-off out of this workflow and into tcschimera.

This repository stops at ranked candidates. `tcschimera
<https://github.com/mjl1117/tcs-cloning>`_ starts from a parts table and ends at
oligos you can order, so the two halves meet at that table and nowhere else —
its own ``src/tcschimera/parts.py`` says the parts table is the hand-off point
from a genome-mining pipeline. This rule is the other end of that sentence.

The rule emits three files into ``results/tcschimera/``:

* ``parts.tsv`` — one row per protein in tcschimera's canonical schema, with
  HAMP coordinates and their provenance.
* ``tcschimera_config.yaml`` — which part is the chassis kinase and regulator,
  which regulators may donate a DNA-binding domain, which kinase/regulator
  pairs form a phosphorelay. Needed, not a nicety: tcschimera's default chassis
  is ``NarX``/``NarL`` and it raises ``chassis part 'NarX' not present in the
  parts table`` against any mined table.
* ``promoter_recommendations.tsv`` — the characterized output promoters this
  workflow recommends per regulator, kept separate because they are names from
  the literature rather than sequence. See the script's docstring for why they
  are not written into the parts table's ``output_promoter`` column.

Then, in a checkout with tcschimera installed:

    tcschimera validate --parts results/tcschimera/parts.tsv
    tcschimera design   --parts results/tcschimera/parts.tsv \\
                        --config results/tcschimera/tcschimera_config.yaml \\
                        --out results/tcschimera/designs

tcschimera is NOT a dependency of this workflow and is not in any env file
here. Nothing in this repository imports it; the hand-off is a file, which is
the point — the parts table is readable, diffable and checkable without either
tool being installed. ``tcschimera validate`` is the check that it is right.

There is a second, narrower hand-off that needs no parts table at all: the
sensor-swap screening subcommands take an HK FASTA and a domtblout directly,
both of which this workflow already produces.

    tcschimera candidates --seqs results/representatives/hk_reps.faa \\
                          --domtbl results/domains/hk_reps_domtbl.txt
"""


rule tcschimera_parts:
    """Emit a tcschimera-format parts table from the chimera results.

    Inputs are deliberately the scored candidate tables plus the sequences and
    the HAMP domain table, and NOT the structural screen. The screen needs
    network access to UniProt and EBI and a working ESMFold, so making the
    hand-off depend on it would put the one output that connects the two halves
    of this project behind the stages most likely to fail on someone else's
    machine. The screen's structural confidence is a filter to apply to the
    parts table afterwards, not a precondition for having one.
    """
    input:
        chimera_candidates="results/chimera_targets/chimera_candidates.tsv",
        hamp_swap_candidates="results/chimera_targets/hamp_swap_candidates.tsv",
        hk_reps="results/representatives/hk_reps.faa",
        rr_reps="results/representatives/rr_reps.faa",
        # HAMP coordinates. The parts table records per part where its
        # coordinates came from, and this file is the only source of them the
        # workflow itself produces — everything here is tagged
        # hamp_source=pfam_domtbl.
        domtbl="results/domains/hk_reps_domtbl.txt",
        # cognate HK/RR adjacency, for partner_id and the relay pairs
        operons=expand("results/operons/{genome}.tsv", genome=genomes),
    output:
        parts="results/tcschimera/parts.tsv",
        config="results/tcschimera/tcschimera_config.yaml",
        promoters="results/tcschimera/promoter_recommendations.tsv",
    params:
        top_pairs=config.get("handoff_top_pairs", 25),
        top_dbd_donors=config.get("handoff_top_dbd_donors", 12),
        min_rr_length=config.get("handoff_min_rr_length", 180),
        # A tcschimera chassis JSON, if you have one. Without it the
        # output_promoter column is left blank and tcschimera falls back to its
        # chassis default, because it resolves that column against the chassis
        # and raises KeyError on a promoter the chassis does not define.
        chassis=("--chassis " + config["handoff_chassis"]
                 if config.get("handoff_chassis") else ""),
        cross_family=("--cross_family_donors"
                      if config.get("handoff_cross_family_donors", False) else ""),
    log:
        "logs/tcschimera_parts.log"
    conda:
        "../envs/python.yaml"
    shell:
        """
        mkdir -p logs
        python {SCRIPTS}/export_tcschimera_parts.py \
            --chimera_candidates   {input.chimera_candidates} \
            --hamp_swap_candidates {input.hamp_swap_candidates} \
            --hk_reps              {input.hk_reps} \
            --rr_reps              {input.rr_reps} \
            --domtbl               {input.domtbl} \
            --operon_dir           results/operons \
            --outdir               results/tcschimera \
            --top_pairs            {params.top_pairs} \
            --top_dbd_donors       {params.top_dbd_donors} \
            --min_rr_length        {params.min_rr_length} \
            {params.chassis} {params.cross_family} 2>&1 | tee {log}
        """
