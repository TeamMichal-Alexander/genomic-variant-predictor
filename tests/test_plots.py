"""Testy wykresu F1 i krzywych warstw (OpenSpec `e4-probe-layers`, capability `result-figures`)."""

from __future__ import annotations

import numpy as np
import pytest
from PIL import Image

from wyrocznia import analysis as A
from wyrocznia import plots

PRE = ["pre_s0", "pre_s1", "pre_s2"]
RAND = ["rand_s0", "rand_s1", "rand_s2"]


@pytest.fixture
def bm():
    rng = np.random.default_rng(0)
    means = {}
    for pool in ("down", "site"):
        for l in range(7):
            for m in PRE:
                means[A.column_name(m, pool, l)] = 0.56 + 0.01 * l
            for m in RAND:
                means[A.column_name(m, pool, l)] = 0.56
    names = list(means)
    boot = np.array([means[n] for n in names])[None, :] + 0.005 * rng.normal(size=(200, len(names)))
    return A.BootMatrix(names=names, boot=boot, point=means, n_boot=200, seed=0)


def test_layer_curves(bm):
    c = A.layer_curves(bm, PRE, RAND, "down")
    assert len(c["pre"]["mean"]) == 7 and len(c["pre"]["seeds"]) == 3
    lo, hi = np.array(c["pre"]["ci"]).T
    assert (lo <= np.array(c["pre"]["mean"]) + 0.01).all() and (hi >= np.array(c["pre"]["mean"]) - 0.01).all()


def test_f1_files(bm, tmp_path):
    curves = {pool: A.layer_curves(bm, PRE, RAND, pool) for pool in ("down", "site")}
    paths = plots.plot_f1(curves, {"trinukleotyd": 0.586, "k-mery": 0.584, "liczba wariantów genu": 0.564},
                          n=36893, n_genes=6478, out_dir=tmp_path)
    names = sorted(p.name for p in paths)
    assert names == ["F1_layers.pdf", "F1_layers.png"]
    dpi = Image.open(tmp_path / "F1_layers.png").info["dpi"]
    assert dpi[0] == pytest.approx(300, abs=1)
