"""A Remodel blueprint's edits must be interior to the rebuilt segment.

Neither arm of this is documented, and the two fail in opposite ways, which is
why it needs a test rather than a comment. Measured on WP_162265031.1, a
464-residue ESMFold model with a 20-residue span between the anchors:

  INSERTION, +7 residues
    inserts abutting the fixed residue at hamp_start   FAILED, seqpos range
    inserts interior to the rebuilt segment            ok, 471 residues
    interior, plus a rebuilt residue on each flank     ok, 471 residues
    interior, inserted as loop rather than helix       ok, 471 residues

  DELETION, -7 residues
    omitted run abutting the fixed residue at hamp_start   no-op, 464 residues
    omitted run abutting the fixed residue at sensor_end   no-op, 464 residues
    omitted run interior, rebuilt residues both flanks     457 residues
    interior, rebuilt as loop rather than helix            457 residues

An adjacent insertion raises Rosetta's "Pose::residue(seqpos) out of range",
which reads as a coordinate bug rather than a layout rule. An adjacent deletion
is worse: it succeeds, returns a pose of the original length, and says nothing.
`reuse = natural[:linker_len]` took the surplus off the tail, so the omitted run
always abutted hamp_start and no shortening design ever shortened anything,
while the results table recorded a -1 heptad shift for each one. That is a third
of the design matrix, and the register shift is the scientific premise of the
stage.

The secondary-structure letter does not matter in either arm. Only the position
does. These tests therefore assert position, and are pure blueprint arithmetic:
no PyRosetta, so they run anywhere.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "workflow" / "scripts"))

import remodel_linker_design as rld


CHAIN = 464
SENSOR_END = 219
HAMP_START = 240
NATURAL = list(range(SENSOR_END + 1, HAMP_START))      # 220..239, 20 residues


@pytest.fixture
def seq():
    """A one-letter code per residue; the real one comes from the structure."""
    return {i: "A" for i in range(1, CHAIN + 1)}


def parse(path):
    """-> (lines, residues present, insertion line indices)."""
    lines = [l.split() for l in Path(path).read_text().splitlines() if l.strip()]
    present = [int(l[0]) for l in lines if l[0] != "0"]
    inserts = [i for i, l in enumerate(lines) if l[0] == "0"]
    return lines, present, inserts


def write(tmp_path, seq, linker_len):
    p = tmp_path / f"len{linker_len}.bp"
    rld.write_blueprint(p, CHAIN, SENSOR_END, HAMP_START, linker_len, seq)
    return p


def test_every_input_residue_outside_the_span_is_listed(tmp_path, seq):
    """Remodel needs a line per input residue; omission is how you delete one.

    So a residue missing from outside the rebuilt span is an accidental
    deletion somewhere else in the protein, not a design.
    """
    for linker_len in (13, 20, 27):
        _, present, _ = parse(write(tmp_path, seq, linker_len))
        outside = set(range(1, CHAIN + 1)) - set(NATURAL)
        assert outside <= set(present), (
            f"len{linker_len} drops residues outside the rebuilt span: "
            f"{sorted(outside - set(present))[:5]}")
        # and the listed residues are in ascending order, as the format requires
        assert present == sorted(present)


def test_shortening_omits_an_interior_run(tmp_path, seq):
    """-7: the omitted residues are contiguous and touch neither anchor."""
    _, present, inserts = parse(write(tmp_path, seq, 13))

    assert inserts == [], "shortening must not also insert"
    omitted = sorted(set(NATURAL) - set(present))
    assert len(omitted) == 7
    assert omitted == list(range(omitted[0], omitted[-1] + 1)), \
        "the omitted residues must be one contiguous run"

    # The flanks are what make the omission interior. Without at least one
    # rebuilt residue on each side, Remodel silently declines to delete.
    assert NATURAL[0] in present, "omission abuts the fixed residue at sensor_end"
    assert NATURAL[-1] in present, "omission abuts the fixed residue at hamp_start"

    # Resulting chain is 7 shorter, which is the whole point.
    assert len(present) + len(inserts) == CHAIN - 7


def test_lengthening_inserts_interior_to_the_rebuilt_segment(tmp_path, seq):
    """+7: no `0 x` line is adjacent to a fixed `.` residue."""
    lines, present, inserts = parse(write(tmp_path, seq, 27))

    assert len(inserts) == 7
    assert set(NATURAL) <= set(present), "lengthening must not also delete"
    for i in inserts:
        for j in (i - 1, i + 1):
            if 0 <= j < len(lines) and lines[j][0] != "0":
                assert lines[j][2] != ".", (
                    f"insertion at line {i} abuts a fixed residue "
                    f"({lines[j][0]})")
    assert len(present) + len(inserts) == CHAIN + 7


def test_unchanged_length_neither_inserts_nor_deletes(tmp_path, seq):
    """The natural length reuses every position and resizes nothing.

    This is the arm that made the deletion bug hard to see: at design_length 24
    against a natural linker of 24 the model came out at 464 residues, and so
    did design_length 17, so the two were indistinguishable in the table.
    """
    _, present, inserts = parse(write(tmp_path, seq, len(NATURAL)))
    assert inserts == []
    assert set(NATURAL) <= set(present)
    assert len(present) == CHAIN


@pytest.mark.parametrize("linker_len", [13, 20, 27])
def test_blueprint_length_matches_the_requested_design_length(tmp_path, seq,
                                                              linker_len):
    """Total lines = the residue count the design claims it will produce.

    remodel_linker_design.py asserts the same identity against the pose Rosetta
    returns (n_residues_expected / length_ok). Checking it on the blueprint too
    separates "we asked for the wrong thing" from "Rosetta did not do what we
    asked", which is exactly the distinction the deletion bug destroyed.
    """
    lines, _, _ = parse(write(tmp_path, seq, linker_len))
    assert len(lines) == CHAIN + linker_len - len(NATURAL)


def test_short_natural_linker_still_gets_interior_flanks(tmp_path, seq):
    """A 2-residue natural linker has no interior, so the segment widens.

    WP_011345432.1 is the real case: sensor_end 168, hamp_start 171 under the
    Pfam anchor, so two residues between them. Without widening, the insertion
    has nowhere to go but against a fixed residue.
    """
    p = tmp_path / "tiny.bp"
    rld.write_blueprint(p, CHAIN, 168, 171, 9, seq)
    lines, _, inserts = parse(p)
    assert inserts, "a 9-residue linker from a 2-residue span must insert"
    for i in inserts:
        for j in (i - 1, i + 1):
            if 0 <= j < len(lines) and lines[j][0] != "0":
                assert lines[j][2] != ".", (
                    "insertion abuts a fixed residue despite widening")
