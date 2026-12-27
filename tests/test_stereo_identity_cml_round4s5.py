"""Identidad estereoquímica de la matriz completa a través de CML (sección 4f)."""

from __future__ import annotations

import pytest

pytest.importorskip("rdkit")

from test_stereo_identity_matrix_round4s4 import (  # noqa: E402
    CASES,
    _assert_identity,
    _canvas,
    _expected,
    _import,
    _reopened,
)


@pytest.mark.parametrize("name", CASES)
def test_r4s5_cmsn_cml_cmsn_keeps_the_molecule(name) -> None:
    from chemuson.chemio.cml_io import cml_to_molgraph, molgraph_to_cml

    opened = _reopened(_canvas(_import(CASES[name][0])))
    converted = _canvas(cml_to_molgraph(molgraph_to_cml(opened.model)))
    _assert_identity(_reopened(converted).model, _expected(name), "CMSN → CML → CMSN")
