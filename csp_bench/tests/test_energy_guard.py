"""F8 and the collapse guard, with a stand-in potential that returns fixed energies."""
from types import SimpleNamespace

import pytest
from pymatgen.core import Lattice, Structure

from csp_bench.cascade import assign_bucket
from csp_bench.energy import energy_metrics

GT = Structure.from_spacegroup("Fm-3m", Lattice.cubic(5.64), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.5]])
PRED = Structure(Lattice.tetragonal(4.0, 9.0), ["Na", "Cl"], [[0, 0, 0], [0.5, 0.5, 0.2]])


class FixedEnergy:
    """Returns every structure unchanged: energy 0 for the reference, ``dE`` for anything else."""

    def __init__(self, dE):
        self.dE = dE

    def relax(self, structure, **_):
        return SimpleNamespace(structure=structure, energy_per_atom=0.0 if structure is GT else self.dE)


@pytest.mark.parametrize(
    "dE, found_lower, collapsed",
    [(-0.004, False, False), (-0.12, True, False), (-0.6, False, True)],
)
def test_energy_metrics_thresholds(dE, found_lower, collapsed):
    e = energy_metrics(PRED, GT, FixedEnergy(dE))
    assert (e.found_lower, e.collapsed) == (found_lower, collapsed)


def test_collapse_is_not_f8():
    unguarded = assign_bucket(PRED, GT, FixedEnergy(-0.12)).bucket
    collapsed = assign_bucket(PRED, GT, FixedEnergy(-0.6)).bucket
    no_gain = assign_bucket(PRED, GT, FixedEnergy(0.1)).bucket
    assert unguarded == "F8"
    assert collapsed == no_gain != "F8"
