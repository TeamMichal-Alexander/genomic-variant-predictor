"""Testy mutagenezy in silico (OpenSpec `e10-mutagenesis-figures`, capability `in-silico-mutagenesis`)."""

from __future__ import annotations

import copy
import json

import numpy as np
import pandas as pd
import pytest
import torch

from wyrocznia import mutagenesis as MU
from wyrocznia.extract import extract_pairs
from wyrocznia.model import DNAGPT, GPTConfig
from wyrocznia.utils import REPO_ROOT, load_config

TINY = {"vocab_size": 5, "ctx_len": 64, "n_layer": 3, "n_head": 2, "d_model": 16, "d_ff": 32, "dropout": 0.0}
VAR, FLANK = 32, 6


def tiny_model(seed=0):
    torch.manual_seed(seed)
    return DNAGPT(GPTConfig(**TINY)).eval()


def make_table(n=400, n_genes=60, seed=0):
    rng = np.random.default_rng(seed)
    t = pd.DataFrame({"variation_id": 1000 + np.arange(n), "gene": [f"g{i}" for i in rng.integers(0, n_genes, n)]})
    return t, rng.integers(0, 2, n), rng.integers(0, 2, n)


def test_params():
    cfg = load_config(REPO_ROOT / "configs" / "default.yaml")
    p = MU.mut_params(cfg)
    assert p["classes"] == ["TP", "TN", "FP", "FN"] and p["n_per_class"] == 5 and set(p["groups"]) == {"pre", "rand"}
    c = copy.deepcopy(cfg)
    del c["mutagenesis"]["flank"]
    with pytest.raises(KeyError, match="flank"):
        MU.mut_params(c)
    cfg["mutagenesis"]["classes"] = ["TP", "XX"]
    with pytest.raises(ValueError, match="XX"):
        MU.mut_params(cfg)


def test_categories():
    assert MU.categories([1, 0, 0, 1], [1, 0, 1, 0]).tolist() == ["TP", "TN", "FP", "FN"]
    with pytest.raises(ValueError):
        MU.categories([1, 2], [0, 1])


def test_select_variants_rule():
    t, y, pred = make_table()
    a = MU.select_variants(t, y, pred, ["TP", "TN", "FP", "FN"], 5, seed=0)
    b = MU.select_variants(t, y, pred, ["TP", "TN", "FP", "FN"], 5, seed=0)
    assert a.equals(b)                                                    # powtarzalność
    assert len(a) == 20 and a["gene"].nunique() == 20                     # jeden wariant na gen
    assert a["category"].value_counts().to_dict() == {"TP": 5, "TN": 5, "FP": 5, "FN": 5}
    assert a["category"].tolist() == ["TP"] * 5 + ["TN"] * 5 + ["FP"] * 5 + ["FN"] * 5
    back = dict(zip(t["variation_id"], MU.categories(y, pred)))
    assert all(back[v] == c for v, c in zip(a["variation_id"], a["category"]))
    assert not a.equals(MU.select_variants(t, y, pred, ["TP", "TN", "FP", "FN"], 5, seed=1))


def test_select_variants_too_few():
    t, y, pred = make_table(n=40, n_genes=3)                              # tylko 3 geny
    with pytest.raises(ValueError, match="kategoria"):
        MU.select_variants(t, y, pred, ["TP", "TN", "FP", "FN"], 5, seed=0)


def test_substitutions_and_windows():
    rng = np.random.default_rng(0)
    w = rng.integers(0, 4, 64).astype(np.uint8)
    subs = MU.substitutions(w, VAR, FLANK)
    assert len(subs) == 2 * FLANK * 3 and all(o != 0 and -FLANK <= o <= FLANK for o, _ in subs)
    assert all(b != w[VAR + o] for o, b in subs)                          # nigdy litera już obecna
    m = MU.mutated_windows(w, VAR, subs)
    assert m.shape == (len(subs) + 1, 64) and np.array_equal(m[0], w)
    assert (m[:, VAR] == w[VAR]).all()                                    # pozycja wariantu nietknięta
    assert all((m[r] != w).sum() == 1 for r in range(1, len(m)))          # dokładnie jedna zamiana
    w[VAR - 2] = MU.N_CODE                                                # N: nie zamieniamy i nie wstawiamy
    subs_n = MU.substitutions(w, VAR, FLANK)
    assert len(subs_n) == (2 * FLANK - 1) * 3 and all(b < 4 for _, b in subs_n)
    with pytest.raises(ValueError, match="poza okno"):
        MU.substitutions(w, 2, FLANK)


def test_default_config_gives_300_substitutions():
    cfg = load_config(REPO_ROOT / "configs" / "default.yaml")
    w = np.random.default_rng(1).integers(0, 4, 512).astype(np.uint8)
    assert len(MU.substitutions(w, int(cfg["data"]["var_index"]), int(cfg["mutagenesis"]["flank"]))) == 300


def make_batch(n=3, seed=0):
    rng = np.random.default_rng(seed)
    windows = rng.integers(0, 4, (n, 64)).astype(np.uint8)
    alts = ((windows[:, VAR] + 1) % 4).astype(np.uint8)
    return windows, alts, MU.build_batch(windows, alts, VAR, FLANK)


def test_build_batch():
    windows, alts, b = make_batch()
    assert len(b["windows"]) == 3 * (2 * FLANK * 3 + 1) and (b["letter"] < 0).sum() == 3
    assert (b["windows"][:, VAR] != b["alt"]).all()                       # REF i ALT różnią się w pozycji wariantu
    for v in range(3):
        rows = b["variant"] == v
        assert np.array_equal(b["windows"][rows][0], windows[v]) and (b["alt"][rows] == alts[v]).all()


def test_scores_with_tiny_model_and_causality():
    """Wynik bazowy = wynik liczony wprost; zamiana na prawo od wariantu nie zmienia stanów przed nią."""
    windows, alts, b = make_batch()
    model, layer = tiny_model(), 2
    coef = np.random.default_rng(3).normal(size=16)
    feat = lambda W, A: extract_pairs(model, W, A, VAR, 16).down[:, layer]
    score = lambda X: 1 / (1 + np.exp(-(X @ coef)))
    scores = MU.group_scores(b, [feat, feat], [score, score])
    ids = np.array([11, 22, 33])
    df, base = MU.delta_table(b, scores, ids, "pre")
    direct = score(extract_pairs(model, windows, alts, VAR, 16).down[:, layer])
    np.testing.assert_allclose(base, direct, atol=1e-6)
    assert MU.check_base(base, direct, ids, 1e-5, "pre") < 1e-5
    with pytest.raises(ValueError, match="22"):
        MU.check_base(base, direct + np.array([0, 0.5, 0]), ids, 0.005, "pre")
    assert len(df) == 3 * 2 * FLANK * 3 and set(df["letter"]) <= set("ACGT") and (df["offset"] != 0).all()
    assert df["delta_score"].abs().max() > 0
    # przyczynowość: zamiana w pozycji j > wariant nie zmienia stanów ukrytych na pozycjach < j
    w2 = windows[:1].copy()
    w2[0, VAR + 4] = (w2[0, VAR + 4] + 1) % 4
    with torch.no_grad():
        h1 = model(torch.from_numpy(windows[:1].astype(np.int64)), return_hidden=True)[2][layer]
        h2 = model(torch.from_numpy(w2.astype(np.int64)), return_hidden=True)[2][layer]
    assert float((h1[:, :VAR + 4] - h2[:, :VAR + 4]).abs().max()) < 1e-5
    assert float((h1[:, VAR + 4:] - h2[:, VAR + 4:]).abs().max()) > 1e-4
    with pytest.raises(ValueError, match="seed"):
        MU.group_scores(b, [feat], [score, score])


def make_deltas():
    rows = []
    for g, scale in (("pre", 1.0), ("rand", 0.5)):
        for vid in (1, 2):
            for off in (-2, -1, 1, 2):
                for letter, sign in (("A", 1), ("C", -1), ("G", 1)):
                    # |Δ| maleje z odległością; lewa strona dwa razy silniejsza
                    val = scale * (0.02 if off < 0 else 0.01) / abs(off)
                    rows.append({"variation_id": vid, "group": g, "offset": off, "letter": letter,
                                 "delta_score": sign * val * (1.0 if letter != "G" else 0.5)})
    return pd.DataFrame(rows)


def test_distance_curve_and_summary():
    d = make_deltas()
    c = MU.distance_curve(d)
    pre = c[c["group"] == "pre"].set_index("offset")["mean"]
    assert pre[-1] == pytest.approx(0.02) and pre[1] == pytest.approx(0.01) and pre[-2] == pytest.approx(0.01)
    s = MU.summarize(d, {"pre": 0.015, "rand": 0.015}, {1: "TP", 2: "FN"})
    g = s["groups"]["pre"]
    assert g["left_mean_of_max"] == pytest.approx(0.015) and g["right_mean_of_max"] == pytest.approx(0.0075)
    assert g["max_abs_delta"] == pytest.approx(0.02) and g["mean_max_per_variant_in_sd"] == pytest.approx(0.02 / 0.015)
    assert g["share_abs_delta_above_sd"] == pytest.approx(4 / 24)          # tylko zamiany 0,02
    assert s["groups"]["rand"]["max_abs_delta"] == pytest.approx(0.01)
    assert set(g["mean_max_per_variant_by_category"]) == {"TP", "FN"} and s["n_variants"] == 2
    text = json.dumps(s, ensure_ascii=False)
    assert "opisowa" in s["note"] and "verdict" not in text and '"p"' not in text and "p_holm" not in text


def test_save_outputs(tmp_path):
    d = make_deltas()
    MU.save_outputs(tmp_path / "m", d, MU.distance_curve(d), MU.summarize(d, {"pre": 0.1, "rand": 0.1}, {1: "TP", 2: "TN"}))
    assert pd.read_parquet(tmp_path / "m" / "delta_scores.parquet").shape == d.shape
    assert (tmp_path / "m" / "distance_curve.csv").exists() and json.loads((tmp_path / "m" / "summary.json").read_text())


def test_committed_selection_follows_rule():
    """Strażnik: zapisana lista ma po 5 wariantów w kategorii, różne geny i kategorie zgodne z etykietą i predykcją."""
    f = REPO_ROOT / "results" / "mutagenesis" / "selected.csv"
    if not f.exists():
        pytest.skip("lista wariantów jeszcze nie zapisana")
    s = pd.read_csv(f)
    assert len(s) == 20 and s["gene"].nunique() == 20
    assert s["category"].value_counts().to_dict() == {"TP": 5, "TN": 5, "FP": 5, "FN": 5}
    assert MU.categories(s["label_2026"], s["pred_main"]).tolist() == s["category"].tolist()
