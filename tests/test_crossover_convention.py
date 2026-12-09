"""The crossover bond sits between motif positions 2 and 3, not on position 1.

`junction_pos` is the fully conserved Asn -- position 1 of the N-x-(M/L) motif.
The crossover is two residues 3' of it. From the reference definition this
pipeline is built on (Peruzzi JA et al., PNAS 120:e2218610120 (2023), Fig. 4B,
transferred from NarX/P0AFA2, as recorded in tcschimera's
crossover_definitions.json):

    NarX motif      Asn217 - Asn218 - Met219
    conserved col   217                        <- junction_pos
    crossover       after Asn218               <- between positions 2 and 3

    "the sensing parent contributes ... up to and including the residue
     aligned to NarX Asn218; the kinase parent contributes from the residue
     aligned to NarX Met219 ... to its C-terminus"

build_chimera_sequences.py cut at junction_pos itself, so every chimera it
built placed the crossover two residues N-terminal of the published one and
took the conserved Asn from the DONOR rather than the acceptor. Nothing caught
it: the shift is the same size on both sides, so the chimera came out the right
total length, and the inspection window was taken around the cut, so it always
looked self-consistent.

Also note where this is in HAMP. NarX's HAMP landmark is 176-228, so a
crossover after 218 is ~81% through the domain -- the AS2-proximal half, not
the start of AS1. Several docstrings here said "AS-1", and that wording was
taken at face value long enough to cost a round of analysis, so the position is
asserted numerically below rather than described.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "workflow" / "scripts"))

# NarX landmarks, from the reference definition.
NARX_HAMP = (176, 228)
NARX_MOTIF = (217, 218, 219)        # Asn - Asn - Met
NARX_CROSSOVER_AFTER = 218


def test_reference_crossover_is_in_the_as2_proximal_half():
    """~81% through HAMP. Guards the 'AS-1' misreading from coming back."""
    lo, hi = NARX_HAMP
    frac = (NARX_CROSSOVER_AFTER - lo) / (hi - lo)
    assert 0.75 < frac < 0.90, (
        f"crossover at {frac:.0%} of the NarX HAMP span; the reference puts it "
        f"in the AS2-proximal half, so a value near the start means the "
        f"convention has been redefined")


def test_crossover_is_two_residues_after_the_conserved_asn():
    """junction_pos -> cut offsets, stated as arithmetic on the NarX numbers."""
    conserved_asn = NARX_MOTIF[0]
    assert NARX_CROSSOVER_AFTER == conserved_asn + 1, (
        "the sensing parent's last residue is motif position 2")
    first_kinase_residue = NARX_MOTIF[2]
    assert first_kinase_residue == conserved_asn + 2, (
        "the kinase parent's first residue is motif position 3")


@pytest.mark.parametrize("j_a,j_b", [(218, 225), (101, 110), (57, 57)])
def test_chimera_slices_keep_the_acceptor_asn_and_start_donor_at_the_ml(j_a, j_b):
    """The slice arithmetic build_chimera_sequences.py uses.

    Acceptor keeps [:j_a + 1] (through motif position 2) and the donor resumes
    at [j_b + 1:] (motif position 3). Expressed on synthetic sequences so the
    boundary residues are identifiable by construction.
    """
    # acceptor: 'a' everywhere except the motif NAL at j_a..j_a+2
    acc = list("a" * 400)
    acc[j_a - 1:j_a + 2] = list("NAL")
    acc = "".join(acc)
    # donor: 'd' everywhere except the motif NQM at j_b..j_b+2
    don = list("d" * 400)
    don[j_b - 1:j_b + 2] = list("NQM")
    don = "".join(don)

    sensor_part = acc[:j_a + 1]
    hamp_part = don[j_b + 1:]
    chimera = sensor_part + hamp_part

    # The acceptor contributes the conserved Asn and the x after it.
    assert sensor_part[-2:] == "NA", (
        "the acceptor must keep its conserved Asn and motif position 2")
    # The donor contributes from its motif position 3 onward.
    assert hamp_part[0] == "M", (
        "the donor must resume at motif position 3, its M/L")
    # Joined: ...N A | M d d d...
    assert chimera[j_a - 1:j_a + 2] == "NAM"
    # The old behaviour gave the donor's Asn instead; make that explicit.
    old = acc[:j_a - 1] + don[j_b - 1:]
    assert old[j_a - 1] == "N" and old[j_a:j_a + 2] == "QM", \
        "pre-fix cut handed the junction the donor's Asn"
    # and was the same length, which is why it went unnoticed
    assert len(old) == len(chimera)
