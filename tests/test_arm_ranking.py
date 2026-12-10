"""Arms are ranked on the best trajectory per protein, with per-arm sampling.

The design matrix is three arms per candidate: the natural linker shortened by
one heptad, left alone, and lengthened by one heptad. The arms do not sample
alike. Shortening and leaving alone reuse existing backbone positions and
reproduce between trajectories to within a percent; lengthening builds seven
residues de novo and scatters by most of its own score.

Ranking arms on their medians therefore measures sampling as much as design. On
the 2026-12-09 matrix it put the +7 arm last at 3366 REU against 2098 for the
unchanged arm. Re-running that arm alone at six trajectories moved it to 2127,
indistinguishable from the unchanged arm. The arm was not worse; it was sampled
too thinly to show its own best.

These tests pin the two pieces that fix it: trajectories allocated per arm from
measured variance, and a ranking that takes each protein's best trajectory and
reports the remaining scatter alongside it.
"""
import importlib.util
import pathlib

import pandas as pd
import pytest

SCRIPT = (pathlib.Path(__file__).resolve().parents[1]
          / "workflow" / "scripts" / "remodel_linker_design.py")


@pytest.fixture(scope="module")
def rld():
    """The design script, imported without PyRosetta.

    PyRosetta is imported inside the build function, so the module loads in a
    plain environment and the plan arithmetic and ranking are testable without
    a Rosetta install.
    """
    spec = importlib.util.spec_from_file_location("rld_rank", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _rows(spec):
    """Build a results frame from (delta, protein, [scores]) triples."""
    rows = []
    for delta, protein, scores in spec:
        for i, s in enumerate(scores):
            rows.append({"delta_heptads": delta, "protein_id": protein,
                         "design_length": 20 + 7 * delta, "trajectory": i,
                         "total_score": s, "length_ok": True})
    return pd.DataFrame(rows)


# --- trajectory allocation -------------------------------------------------

def test_measured_arms_get_their_measured_counts(rld):
    """The +7 arm gets more trajectories than the two that reproduce."""
    assert rld.trajectories_for(1, floor=2) == 6
    assert rld.trajectories_for(0, floor=2) == 2
    assert rld.trajectories_for(-1, floor=2) == 2


def test_floor_raises_every_arm(rld):
    """--n-designs is a floor, so raising it still raises the quiet arms.

    Without this, asking for more sampling everywhere would silently leave the
    arms whose measured need is lower pinned at that lower number.
    """
    for delta in (-1, 0, 1):
        assert rld.trajectories_for(delta, floor=8) == 8


def test_unmeasured_arm_falls_back_to_the_floor(rld):
    """An offset with no measurement behind it is not given a guessed count."""
    assert rld.trajectories_for(3, floor=4) == 4
    assert 3 not in rld.TRAJECTORIES_BY_DELTA


# --- ranking ---------------------------------------------------------------

def test_ranks_on_best_trajectory_not_on_median(rld):
    """An arm with a worse median but a better best ranks above.

    This is the matrix's own situation. The scattering arm's median is dragged
    up by its bad trajectories while its best trajectory is the design that
    would actually be carried forward.
    """
    res = _rows([
        (0, "P1", [2000, 2000]), (0, "P2", [2100, 2100]),
        (1, "P1", [1800, 9000]), (1, "P2", [1900, 9000]),
    ])
    ranked = rld.rank_arms(res)
    assert ranked.index[0] == 1, "the arm with the better best should rank first"
    assert ranked.loc[1, "best_median"] == pytest.approx(1850)
    assert ranked.loc[0, "best_median"] == pytest.approx(2050)
    # On medians the ordering reverses, which is the behaviour being replaced.
    by_median = res.groupby("delta_heptads")["total_score"].median()
    assert by_median[1] > by_median[0]


def test_groups_by_arm_not_by_design_length(rld):
    """The same absolute length is different arms for different candidates.

    A candidate whose natural linker is 20 has design_length 27 as its +7 arm;
    one whose natural linker is 34 has 27 as its -7 arm. Grouping on length
    averages those two together, and the error is invisible on a dataset where
    every candidate happens to share a natural linker, as the 2026-12-09 matrix
    did.
    """
    res = _rows([(1, "P1", [1000, 1000]), (-1, "P2", [9000, 9000])])
    res["design_length"] = 27          # same length, opposite arms
    ranked = rld.rank_arms(res)
    assert sorted(ranked.index) == [-1, 1]
    assert ranked.loc[1, "best_median"] == pytest.approx(1000)
    assert ranked.loc[-1, "best_median"] == pytest.approx(9000)


def test_scatter_is_reported_with_the_ranking(rld):
    """A still-scattering arm is flagged in the same table it is ranked in.

    The best-of-N for an under-sampled arm is a floor rather than a settled
    number, so the ranking has to carry that caveat rather than leave it to be
    rediscovered.
    """
    res = _rows([
        (0, "P1", [2000, 2000]), (0, "P2", [2000, 2000]),
        (1, "P1", [2000, 8000]), (1, "P2", [2000, 8000]),
    ])
    ranked = rld.rank_arms(res)
    assert not ranked.loc[0, "under_sampled"]
    assert ranked.loc[1, "under_sampled"]
    assert ranked.loc[0, "spread_median"] == pytest.approx(0.0)
    assert ranked.loc[1, "spread_median"] > rld.SPREAD_UNDER_SAMPLED


def test_wrong_length_models_are_excluded(rld):
    """A model that is not the length its arm claims is not a design of it.

    These are tracked separately as a build failure. Letting one into the
    ranking would credit an arm with the score of a molecule it did not build.
    """
    res = _rows([(0, "P1", [2000, 2000]), (1, "P1", [100, 100])])
    res.loc[res.delta_heptads == 1, "length_ok"] = False
    ranked = rld.rank_arms(res)
    assert list(ranked.index) == [0], "the mislengthed arm should not be ranked"


def test_empty_and_unscored_input_return_an_empty_frame(rld):
    """A run that produced nothing reports nothing rather than raising."""
    assert rld.rank_arms(pd.DataFrame()).empty
    res = _rows([(0, "P1", [2000])])
    res["total_score"] = float("nan")
    assert rld.rank_arms(res).empty


def test_single_trajectory_arm_has_zero_spread_and_is_not_flagged(rld):
    """One trajectory cannot disagree with itself, so it is not called scattered.

    The flag means measured disagreement. An arm sampled once has no evidence
    either way, and reporting it as converged would be the wrong reading, so
    the spread is zero and the operator sees n_models to judge it.
    """
    res = _rows([(0, "P1", [2000]), (0, "P2", [2100])])
    ranked = rld.rank_arms(res)
    assert ranked.loc[0, "n_models"] == 2
    assert ranked.loc[0, "n_proteins"] == 2
    assert not ranked.loc[0, "under_sampled"]
