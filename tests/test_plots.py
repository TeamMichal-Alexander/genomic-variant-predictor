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


# --- F2, F4, F5, F6 (OpenSpec e10-mutagenesis-figures) --------------------------------------------

import pandas as pd  # noqa: E402


def _ok(paths):
    assert len(paths) == 2 and all(p.exists() and p.stat().st_size > 1000 for p in paths)
    assert Image.open(paths[0]).size[0] > 500


def test_f2_f4_files(tmp_path):
    rocs = {"main": {"fpr": [0, 0.5, 1], "tpr": [0, 0.6, 1], "auc": 0.56, "label": "sonda pre_s0..s2"},
            "trinuc": {"fpr": [0, 0.4, 1], "tpr": [0, 0.6, 1], "auc": 0.58, "label": "trinuc"}}
    _ok(plots.plot_f2(rocs, 36893, 31292, 5601, tmp_path))
    _ok(plots.plot_f4({"S_main": [[16349, 14943], [2496, 3105]], "T": [[2741, 2412], [1023, 1127]]}, tmp_path))


def test_f5_from_logs_and_from_saved_data(tmp_path):
    steps = np.arange(1, 2001)
    log = pd.DataFrame({"step": steps, "train_loss": 1.6 - 0.2 * steps / 2000,
                        "val_loss": np.where(steps % 500 == 0, 1.5 - 0.1 * steps / 2000, np.nan)})
    data = plots.learning_curve_data({"pre_s0": log, "pre_s1": log}, smooth=100, every=50)
    assert set(data.columns) == {"model", "step", "train_loss", "val_loss"} and data["model"].nunique() == 2
    one = data[data["model"] == "pre_s0"]
    assert len(one) == 40 and one["val_loss"].notna().sum() == 4 and one["step"].max() == 2000
    assert one["train_loss"].iloc[-1] == pytest.approx(log["train_loss"].iloc[-100:].mean())   # średnia krocząca
    f = tmp_path / "f5.csv"
    data.to_csv(f, index=False)
    _ok(plots.plot_f5(pd.read_csv(f), tmp_path))                          # rysuje się z zapisanych danych, bez logów


def test_f6_files(tmp_path):
    rng = np.random.default_rng(0)
    maps = {}
    for g in ("pre", "rand"):
        m = rng.normal(scale=0.01, size=(4, 101))
        m[:, 50] = np.nan                                                 # pozycja wariantu
        m[rng.integers(0, 4, 101), np.arange(101)] = np.nan               # litera referencyjna
        maps[g] = m
    _ok(plots.plot_f6_variant(maps, 50, "F6. Wariant 1 — TP", tmp_path, "F6_mutagenesis_1"))
    curve = pd.DataFrame({"group": ["pre"] * 4 + ["rand"] * 4, "offset": [-2, -1, 1, 2] * 2,
                          "mean": [0.01, 0.02, 0.01, 0.005, 0.005, 0.01, 0.005, 0.002], "median": [0.0] * 8})
    _ok(plots.plot_f6_summary(curve, {"pre": 0.076, "rand": 0.05}, 20, tmp_path))
