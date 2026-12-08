"""Build the profile database the domain search runs against.

The workflow used to point `hmmsearch` at the whole of Pfam-A — 53,275 profiles,
~3.4 GB — while everything downstream reads hits for 15 accessions. That is
~3,800x more profiles than the pipeline has any use for, and it dominated the
runtime of a full run: 3 h 04 m for the 199-genome domain scan.

Subsetting is not merely faster, it is faster in the way that matters. The
measured bottleneck is streaming and parsing the profile database rather than
per-model work, which is why `hmmsearch` does not scale with `--cpu` on the full
library at all (291 s at `--cpu 2` against 294 s at `--cpu 8`, a 0.99x speedup,
with user time pinned near 465 s in both arms). Shrinking the thing being
streamed is the only lever that moves that number.

What it costs: the per-genome `.tbl` files carry hits for these 15 accessions
and nothing else. Everything this workflow computes reads only these, so no
downstream result changes — but a `.tbl` from a subset run is not interchangeable
with one from a full run, and mixing them silently would be a real problem. They
are therefore written under different names, and `hmmsearch_domains` declares the
database as an input so switching `pfam_mode` reruns the scan instead of
reporting success against tables built from the other library.

Set `pfam_mode: full` in config.yaml to search all of Pfam-A instead.
"""

#: The Pfam families this workflow reads. Names are from Pfam-A 37.4; the
#: version suffix is resolved at build time by the rule below.
#:
#: Fourteen of these are matched by accession in screen_hamp_chimeras.py and
#: annotate_chimera_functions.py. The fifteenth, PF00072, is here because
#: 01_detect_domains.py matches by NAME rather than accession, and it requires
#: `Response_reg` to call a protein a response regulator. Leaving it out of the
#: subset does not make the regulator half of the pipeline worse — it deletes
#: it: no protein is classified RR, so results/rr_sequences.faa is empty, and
#: the RR clustering, representatives, annotation and DBD-swap candidate stages
#: all succeed on nothing. Which is exactly the failure mode subsetting has to
#: be checked against, and the reason this list is derived from the code rather
#: than from the set of accessions that happen to appear as string literals.
TCS_PFAM_ACCESSIONS = [
    # HAMP — the signal-transduction linker the sensor swap is cut inside. The
    # only family whose coordinates are read per residue rather than as a
    # presence call: the HAMP junction, and so every chimera this pipeline
    # proposes, is placed from PF00672 alignment coordinates.
    "PF00672",   # HAMP

    # Response regulator receiver domain. Required by NAME ("Response_reg") by
    # the HK/RR classifier — see above. It is also the whole of the RR
    # phylogenetic core: rr_core_domains in config.yaml names it by accession,
    # and the RR tree is built from these residues and nothing else.
    "PF00072",   # Response_reg

    # DHp / phosphoacceptor — the histidine-phosphotransfer half of a kinase.
    # With PF02518 below, this is the HK phylogenetic core (hk_core_domains):
    # the only part of a sensor kinase that is alignable across the family.
    # PF00512 and PF07730 (HisKA, HisKA_3) are also what the classifier needs by
    # name to call a protein a histidine kinase at all. HATPase_c alone is not
    # enough and never was: Hsp90, GyrB and MutL all carry it.
    "PF00512",   # HisKA
    "PF07730",   # HisKA_3
    "PF08447",   # PAS_3
    "PF13589",   # HATPase_c_3
    "PF13188",   # PAS_8

    # CA — the catalytic / ATP-binding half of the kinase.
    "PF02518",   # HATPase_c
    "PF13581",   # HATPase_c_2
    "PF13426",   # PAS_9
    "PF08448",   # PAS_4

    # Sensor-domain families, used to label what a candidate kinase detects.
    "PF02743",   # dCache_1
    "PF02362",   # B3
    "PF01261",   # AP_endonuc_2
    "PF00989",   # PAS
]


rule pfam_subset:
    """Extract the TCS accessions from a full Pfam-A release with hmmfetch.

    Accessions in Pfam-A.hmm are versioned (`PF00672.32`) and the version moves
    with each release, so the keys cannot be hard-coded. The rule reads the
    `ACC` lines out of the library and resolves each unversioned accession to
    whatever version this release carries, which also makes a missing accession
    an error here — naming it — rather than a silently smaller database and a
    domain table that is quietly missing a domain.

    `hmmfetch --index` writes a `.ssi` beside the input, so the directory
    holding Pfam-A.hmm has to be writable. That is the only thing this rule
    needs that is not inside `results/`.
    """
    input:
        full=PFAM_FULL
    output:
        hmm=PFAM_SUBSET,
        resolved="results/pfam_subset/resolved_accessions.txt",
        missing="results/pfam_subset/unresolved_accessions.txt"
    params:
        accessions=TCS_PFAM_ACCESSIONS
    log:
        "logs/pfam_subset.log"
    conda:
        "../envs/hmmer.yaml"
    shell:
        r"""
        mkdir -p results/pfam_subset $(dirname {output.hmm}) logs
        exec > >(tee {log}) 2>&1

        printf '%s\n' {params.accessions} | sort -u > results/pfam_subset/wanted.txt

        # every accession this Pfam release holds, unversioned -> versioned
        grep '^ACC ' {input.full} \
          | awk '{{print $2}}' \
          | awk -F. '{{print $1"\t"$0}}' \
          | sort -u > results/pfam_subset/release_accessions.tsv

        join -t $'\t' results/pfam_subset/wanted.txt \
                      results/pfam_subset/release_accessions.tsv \
          | cut -f2 > {output.resolved}

        join -t $'\t' -v1 results/pfam_subset/wanted.txt \
                           results/pfam_subset/release_accessions.tsv \
          > {output.missing}

        n_want=$(wc -l < results/pfam_subset/wanted.txt)
        n_got=$(wc -l < {output.resolved})
        echo "resolved $n_got of $n_want TCS accessions against {input.full}"
        if [ -s {output.missing} ]; then
            echo "ERROR: this Pfam release does not contain:"
            cat {output.missing}
            echo "Pfam retires and merges families between releases. Check the"
            echo "accession at https://www.ebi.ac.uk/interpro/entry/pfam/ and"
            echo "update TCS_PFAM_ACCESSIONS in workflow/rules/pfam.smk. Do not"
            echo "just drop it: the scripts that read these tables expect it."
            exit 1
        fi

        if [ ! -f {input.full}.ssi ]; then
            echo "indexing {input.full} (once; needs a writable directory)"
            hmmfetch --index {input.full}
        fi
        hmmfetch -o {output.hmm} -f {input.full} {output.resolved}
        hmmpress -f {output.hmm}
        echo "wrote {output.hmm} ($(grep -c '^ACC ' {output.hmm}) profiles)"
        """


rule pfam_download:
    """Fetch a Pfam-A release. 628 MB compressed, 3.4 GB on disk — measured on
    `current_release`, which resolved all 15 of TCS_PFAM_ACCESSIONS with none
    unresolved. A Pfam-A.hmm carries no release number in its header, so the
    release a set of results was built against is only recorded by whatever
    `pfam_release` was pinned to.

    This runs automatically: `pfam_subset` declares PFAM_FULL as an input, so a
    clean checkout fetches the release on the first run rather than failing with
    a missing-input error naming a file the user has never heard of.

    Which release that is, is still a deliberate choice rather than a function
    of when you happened to run it: `pfam_release` in config.yaml pins it, and
    defaults to `current_release`. Pin a numbered release if you need results to
    stay comparable across runs — profile versions move between releases, and
    `pfam_subset` resolves the unversioned accessions against whichever library
    is on disk.

    (This docstring used to claim the rule was deliberately NOT wired into any
    other rule's inputs and had to be run by hand. It was wired in; the
    instruction was wrong in the direction that costs a 3.4 GB download nobody
    needed to trigger manually.)
    """
    output:
        PFAM_FULL
    params:
        release=config.get("pfam_release", "current_release")
    conda:
        "../envs/curl.yaml"
    shell:
        """
        mkdir -p $(dirname {output})
        curl -L --retry 8 --retry-delay 3 --retry-all-errors --fail \
            -o {output}.gz \
            https://ftp.ebi.ac.uk/pub/databases/Pfam/{params.release}/Pfam-A.hmm.gz
        gunzip -c {output}.gz > {output}
        rm -f {output}.gz
        """
