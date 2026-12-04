# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import pytest

from antismash.modules.ripps.chemistry import Masses, calculate_base_masses


@pytest.mark.parametrize("expected,sequence,extra_args",[
    pytest.param(
        Masses(493.202873, 493.641),
        "MAGIC",
        {},
        id="basic"
    ),
    pytest.param(
        Masses(493.202873, 493.64, (492.64, 494.64)),
        "MAGIC",
        {"alternative_deltas": (-1.0, 1.0)},
        id="alternative_deltas"
    ),
    pytest.param(
        Masses(492.202873, 493.64),
        "MAGIC",
        {"monoisotopic_delta": -1.0},
        id="monoisotopic delta"
    ),
    pytest.param(
        Masses(493.202873, 492.64),
        "MAGIC",
        {"delta": -1.0},
        id="average_delta"
    ),
])
def test_calculate_base_masses(expected: Masses, sequence: str, extra_args: dict):
    result = calculate_base_masses(sequence, **extra_args)
    assert result == expected


def test_calculate_base_masses_raises():
    with pytest.raises(ValueError):
        calculate_base_masses("")
