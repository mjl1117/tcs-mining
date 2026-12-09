"""The crossover motif is located by offset from HAMP_end, then ranked.

Two sequence rules, both measured against tcschimera's mapper over 120 mined
kinases (that mapper implements the same reference definition by alignment
transfer from NarX, so it is a cross-check, not experimental ground truth):

1. ANCHOR ON HAMP_end, NOT HAMP_start. Pfam PF00672's ali_from drifts with how
   much of TM2 the profile absorbs, so the distance from HAMP_start to the
   crossover spans tens of residues. ali_to lands on a conserved column. On the
   104 proteins where old and new already agreed, the conserved Asn sits at
   HAMP_end - 7 (median; -7 in 57 cases, -8 in 20, -6 in 18, -5 in 6), and
   -10..-4 covers 92% of all 120.

2. RANK, DO NOT TAKE THE FIRST MATCH. The old detector returned the first
   N-x-[ML] in a 66-residue window from HAMP_start, so a weak motif a few
   residues before HAMP_start beat the real one 40 residues later. Six of its
   16 disagreements were exactly that: the first-match pick sat at -2% to 39%
   of the HAMP span while the correct one sat at 84-86%.

Position 2 is also no longer constrained to non-acidic, matching the reference
definition's own `N[A-Z][ML]`. Excluding D/E was a defensible guard for a
first-match scan but discards real motifs: WP_006428459.1's crossover is NEM at
HAMP_end-6. Acidity is now a scoring term rather than a filter, so it loses a
tie instead of the whole candidate.

Result: agreement 104/120 -> 111/120, 7 newly correct, 0 regressions, and no
silent disagreements left -- all 9 remaining are flagged by one side or the
other.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "workflow" / "scripts"))

import hamp_centric_swap_candidates as H


def _info(hamp_start, hamp_end):
    return {"P": {"hamp_start": hamp_start, "hamp_end": hamp_end,
                  "ext_start": max(1, hamp_start - 30)}}


def _seq(length, motifs):
    """'a'-filled sequence with (1-indexed position, peptide) motifs placed."""
    s = list("a" * length)
    for pos, pep in motifs:
        s[pos - 1:pos - 1 + len(pep)] = list(pep)
    return "".join(s)


def test_picks_the_motif_at_the_expected_offset_not_the_first_one():
    """A decoy near HAMP_start must lose to the real motif near HAMP_end."""
    hs, he = 180, 230
    # decoy at 182 (offset -48), real at he-7 = 223
    seq = _seq(400, [(182, "NSLNS"), (223, "NQMLL")])
    pos = H.find_junction("P", _info(hs, he), {"P": seq})
    assert pos + 1 == 223, (
        "the first match in the window won; selection must be anchored on "
        "HAMP_end and ranked")


def test_breaks_ties_toward_the_expected_offset():
    """Two equally scoring motifs in the band: the nearer offset wins."""
    hs, he = 180, 230
    seq = _seq(400, [(220, "NQMLL"), (223, "NQMLL")])
    pos = H.find_junction("P", _info(hs, he), {"P": seq})
    assert pos + 1 == 223, "expected the candidate at HAMP_end-7"


def test_higher_peruzzi_score_beats_a_nearer_weak_motif():
    """Score is ranked above offset: a 5/5 at -6 beats a 3/5 at -7."""
    hs, he = 180, 230
    # NQMLL scores 5/5; NQMNT scores 3/5 (pos4 N, pos5 T both fail)
    seq = _seq(400, [(223, "NQMNT"), (224, "NQMLL")])
    pos = H.find_junction("P", _info(hs, he), {"P": seq})
    assert H.score_motif(seq, pos) == 5
    assert pos + 1 == 224


def test_acidic_position_two_is_found_not_discarded():
    """NEM is a real motif. The old regex N[^DE][ML] could not see it."""
    hs, he = 98, 147
    seq = _seq(300, [(141, "NEMQR")])          # offset -6
    pos = H.find_junction("P", _info(hs, he), {"P": seq})
    assert pos is not None and pos + 1 == 141, (
        "an acidic position 2 must cost a scoring point, not the candidate")


def test_nothing_in_the_band_is_flagged_and_falls_back():
    """A call made only by the wide scan says so, rather than looking clean."""
    hs, he = 180, 230
    seq = _seq(400, [(182, "NSLNS")])          # only a decoy, far from he-7
    pos, flag = H.find_junction("P", _info(hs, he), {"P": seq},
                                return_flag=True)
    assert pos + 1 == 182, "the fallback should still produce a call"
    assert "no-motif-in-expected-band" in flag


def test_missing_hamp_end_is_flagged():
    """An older hamp_linker_regions.faa has no HAMP_end; degrade loudly."""
    hs = 180
    seq = _seq(400, [(182, "NQMLL")])
    info = {"P": {"hamp_start": hs, "hamp_end": None, "ext_start": 150}}
    pos, flag = H.find_junction("P", info, {"P": seq}, return_flag=True)
    assert pos is not None
    assert "no-HAMP-end-anchor" in flag


def test_no_motif_at_all_returns_none_with_a_reason():
    pos, flag = H.find_junction("P", _info(180, 230), {"P": "a" * 400},
                                return_flag=True)
    assert pos is None
    assert "no-motif-found" in flag


def test_header_parser_reads_hamp_end(tmp_path):
    """extract_hamp_linkers.py writes HAMP_end; this is that interface."""
    f = tmp_path / "h.faa"
    f.write_text(">WP_1.1_HAMP_180 HAMP_start=180 HAMP_end=234 "
                 "extracted_residues=150-229\nACDEFGHIKL\n")
    rec = H.parse_hamp_fasta(str(f))
    assert rec["WP_1.1"]["hamp_start"] == 180
    assert rec["WP_1.1"]["hamp_end"] == 234


def test_header_parser_tolerates_a_missing_hamp_end(tmp_path):
    f = tmp_path / "h.faa"
    f.write_text(">WP_1.1_HAMP_180 HAMP_start=180 "
                 "extracted_residues=150-229\nACDEFGHIKL\n")
    rec = H.parse_hamp_fasta(str(f))
    assert rec["WP_1.1"]["hamp_end"] is None
