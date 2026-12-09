"""`--delta-heptads` selects which length arms a design run builds.

The design matrix is three arms per candidate: the natural linker shortened by
one heptad, left alone, and lengthened by one heptad. In the first full run the
two arms that reuse existing positions reproduced between trajectories to
within a fraction of a percent, while the +7 arm did not: three of four
completed pairs disagreed by more than 40% (2123 vs 3112, 2140 vs 3991, 2901 vs
5098 REU). Residue counts were correct in all 26 designs, so the spread is
sampling variance in building seven residues de novo.

Re-running one arm at a higher trajectory count is the way to measure that, and
it should not rebuild the arms that already converged. This filter is how an arm
is selected. The tests are plan arithmetic and import no PyRosetta.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "workflow" / "scripts"))

from remodel_linker_design import (parse_delta_heptads,
                                   select_design_lengths)


def _arms(natural, heptads, spec):
    """The design lengths a run would build, given a --delta-heptads spec.

    Calls the same selection main() uses, so a regression there fails here.
    """
    want = parse_delta_heptads(spec)
    return [n for n, _delta in select_design_lengths(natural, heptads, want)]


def test_no_spec_builds_every_arm():
    """The default has to stay the full matrix."""
    assert _arms(20, 1, None) == [13, 20, 27]


def test_single_arm_is_selected_by_its_offset():
    assert _arms(20, 1, "1") == [27]
    assert _arms(20, 1, "0") == [20]
    assert _arms(20, 1, "-1") == [13]


def test_several_arms_can_be_selected():
    assert _arms(20, 1, "-1,0") == [13, 20]
    assert _arms(20, 1, "-1,1") == [13, 27]


def test_offsets_are_relative_to_the_natural_linker():
    """A different natural length moves the arms, and the offsets follow."""
    assert _arms(34, 1, "1") == [41]
    assert _arms(34, 1, "-1") == [27]
    # 27 is the +7 arm of a 20-residue linker and the -7 arm of a 34-residue
    # one, so selecting on absolute length would pick the wrong arm here.
    assert _arms(20, 1, "-1") == [13]


def test_wider_heptad_range_exposes_more_offsets():
    assert _arms(20, 2, None) == [6, 13, 20, 27, 34]
    assert _arms(20, 2, "2") == [34]
    assert _arms(20, 2, "-2,2") == [6, 34]


def test_an_unavailable_offset_selects_nothing():
    """main() turns this into an exit that names the available offsets."""
    assert _arms(20, 1, "9") == []


def test_whitespace_and_duplicates_are_tolerated():
    assert parse_delta_heptads(" 1 , 1 ") == {1}
    assert parse_delta_heptads("0,") == {0}


@pytest.mark.parametrize("spec", ["x", "1,x", "1.5", "", ",", " "])
def test_malformed_specs_raise(spec):
    """Reported at startup rather than as an empty matrix later."""
    with pytest.raises(ValueError):
        parse_delta_heptads(spec)


def test_floor_still_applies_under_a_filter():
    """in_phase_lengths drops lengths below its floor before the filter runs."""
    # natural 6, two heptads: -2 would be -8 and -1 would be -1, both dropped.
    assert _arms(6, 2, None) == [6, 13, 20]
    assert _arms(6, 2, "-1") == []
