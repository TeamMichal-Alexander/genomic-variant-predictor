#!/usr/bin/env python
"""Mutageneza in silico (OpenSpec e10-mutagenesis-figures, TECHNICAL §15). Analiza OPISOWA.

Dla wariantów z `results/mutagenesis/selected.csv` (wybranych skryptem 09 według reguły z configu)
zamienia jedną literę w pozycjach wariant ± flank jednocześnie w oknie REF i ALT i liczy zmianę
wyniku sondy głównej — z zapisanych współczynników sond końcowych, bez uczenia. To samo dla modeli
o losowych wagach (kontrola). Sprawdza, że wynik bazowy zgadza się z plikiem predykcji.

Wyjście: results/mutagenesis/{delta_scores.parquet, distance_curve.csv, summary.json, meta.json},
         results/figures/F6_mutagenesis_<variation_id>.{png,pdf}, F6_mutagenesis_summary.{png,pdf}

Przykład:
    python scripts/10_mutagenesis.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wyrocznia import extract as E  # noqa: E402
from wyrocznia import mutagenesis as MU  # noqa: E402
from wyrocznia import plots as PL  # noqa: E402
from wyrocznia import timetest as TT  # noqa: E402
from wyrocznia.utils import REPO_ROOT, get_device, load_config, resolve_path, write_meta  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    args = ap.parse_args()
    cfg = load_config(args.config)
    mp, t = MU.mut_params(cfg), TT.timetest_params(cfg)
    sel_path = REPO_ROOT / mp["selected"]
    if not sel_path.exists():
        sys.exit(f"BŁĄD: brak {sel_path} — najpierw `scripts/09_evaluate_timetest.py --select-mutagenesis`")
    sel = pd.read_csv(sel_path)
    prereg = json.loads((REPO_ROOT / t["prereg_json"]).read_text())
    pred = pd.read_parquet(REPO_ROOT / cfg["evaluate"]["predictions"])
    processed = resolve_path(cfg, "processed")
    t_ids = pd.read_parquet(processed / "T_ids.parquet")["variation_id"].to_numpy()
    if not np.array_equal(t_ids, pred["variation_id"].to_numpy()):
        sys.exit("BŁĄD: kolejność wariantów w pliku predykcji różni się od listy T")
    rows = pd.Index(t_ids).get_indexer(sel["variation_id"])
    if (rows < 0).any():
        sys.exit("BŁĄD: wybrany wariant nie należy do T")
    var_index, flank = int(cfg["data"]["var_index"]), int(mp["flank"])
    windows, alts = np.load(processed / "windows_T.npy")[rows], np.load(processed / "alt_T.npy")[rows]
    batch = MU.build_batch(windows, alts, var_index, flank)
    ids = sel["variation_id"].to_numpy()
    print(f"{len(sel)} wariantów, {len(batch['windows'])} par okien na model (zakres ±{flank})", flush=True)

    device, bp = get_device(), int(cfg["extract"]["batch_pairs"])
    ckpt_root, models_dir = resolve_path(cfg, "checkpoints"), REPO_ROOT / t["out_dir"] / "models"
    seeds, tables, sd_ref, info = list(prereg["seeds"]), [], {}, {}
    t0 = time.perf_counter()
    for group, g in mp["groups"].items():
        layer = int(prereg["methods"][g["probe"]]["layer"])

        def features(k: int):
            def fn(W: np.ndarray, A: np.ndarray) -> np.ndarray:
                tag = f"{g['model']}_s{k}"
                model, _ = E.load_model(E.latest_checkpoint(ckpt_root / tag), cfg, tag=tag, device=device)
                return E.extract_pairs(model, W, A, var_index, bp).down[:, layer]
            return fn

        def scorer(k: int):
            co = TT.load_model_coefs(models_dir / f"{g['probe']}_s{k}.npz")
            return lambda X: TT.score_from_coefs(co, X)

        scores = MU.group_scores(batch, [features(k) for k in seeds], [scorer(k) for k in seeds])
        df, base = MU.delta_table(batch, scores, ids, group)
        expected = pred[f"score_{g['probe']}"].to_numpy()[rows]
        diff = MU.check_base(base, expected, ids, float(mp["base_tolerance"]), f"grupa {group}")
        sd_ref[group] = float(pred[f"score_{g['probe']}"].std())
        info[group] = {"probe": g["probe"], "layer": layer, "base_max_abs_diff": diff}
        tables.append(df)
        print(f"  {group}: sonda {g['probe']} L{layer}, wynik bazowy zgodny z plikiem predykcji do {diff:.2g}, "
              f"SD wyników na T {sd_ref[group]:.4f}  ({time.perf_counter() - t0:.0f} s)", flush=True)

    deltas = pd.concat(tables, ignore_index=True)
    curve = MU.distance_curve(deltas)
    cats = dict(zip(sel["variation_id"], sel["category"]))
    summary = MU.summarize(deltas, sd_ref, cats)
    summary.update(flank=flank, groups_info=info, seconds=round(time.perf_counter() - t0, 1))
    out = REPO_ROOT / mp["out_dir"]
    MU.save_outputs(out, deltas, curve, summary)
    write_meta(out, cfg, extra={"script": "10_mutagenesis.py", "device": device})

    fig_dir = REPO_ROOT / cfg["figures"]["out_dir"]
    offs = np.arange(-flank, flank + 1)
    for _, v in sel.iterrows():
        maps = {}
        for group in mp["groups"]:
            d = deltas[(deltas["variation_id"] == v["variation_id"]) & (deltas["group"] == group)]
            m = np.full((4, len(offs)), np.nan)
            m[[MU.LETTERS.index(x) for x in d["letter"]], d["offset"].to_numpy() + flank] = d["delta_score"].to_numpy()
            maps[group] = m
        title = (f"F6. Wariant {v['variation_id']} ({v['gene']}, chr{v['chrom']}:{v['pos']} {v['ref']}>{v['alt']}) — "
                 f"{v['category']}, wynik sondy {PL._pl(v['score_main'])} · analiza opisowa")
        PL.plot_f6_variant(maps, flank, title, fig_dir, f"F6_mutagenesis_{v['variation_id']}")
    PL.plot_f6_summary(curve, sd_ref, len(sel), fig_dir)

    print("\nPodsumowanie (opisowe):")
    for g, s in summary["groups"].items():
        print(f"  {g}: średnia z max |Δ| na wariant {s['mean_max_per_variant']:.4f} = {s['mean_max_per_variant_in_sd']:.2f} SD; "
              f"lewa {s['left_mean_of_max']:.4f}, prawa {s['right_mean_of_max']:.4f}; blisko (≤5) {s['near_mean_of_max']:.4f}, "
              f"daleko (>25) {s['far_mean_of_max']:.4f}; udział |Δ| > SD {s['share_abs_delta_above_sd']:.4f}")
    print(f"Zapisano {out.relative_to(REPO_ROOT)}/ i {len(sel)} map + wykres zbiorczy w {fig_dir.relative_to(REPO_ROOT)}/ "
          f"({summary['seconds']:.0f} s)")


if __name__ == "__main__":
    main()
