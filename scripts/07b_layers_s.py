#!/usr/bin/env python
"""Sondy warstw 6 modeli + analiza H1/H2/LLR na S_main (plan analizy S_main w dzienniku, D1–D6).

Kroki:
  1. sondy baseline'ów i 6 modeli × 7 warstw × 2 poolingi (pomija gotowe z bieżącą siatką C);
  2. jedna macierz AUC z bootstrapu po genach dla wszystkich metod (+ zero-shot LLR);
  3. H1 (krzywa Δ z jednoczesnym CI, L0, (i), (ii)), H2, LLR, reguła warstwy do prereg;
  4. zapis: results/probe/{summary.csv, oof_*.parquet, h1_h2.json, layer_selection.json, meta.json},
     results/tables/T2_probe.csv, results/figures/F1_layers.{png,pdf}.

Czyta wyłącznie S_main i cechy z features/ — nic ze zbioru T ani z katalogu zaplombowanego (§13.2).

Przykłady:
    python scripts/07b_layers_s.py --config configs/default.yaml
    python scripts/07b_layers_s.py --config configs/default.yaml --force      # policz sondy od nowa
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wyrocznia import analysis as A  # noqa: E402
from wyrocznia import metrics as M  # noqa: E402
from wyrocznia import plots  # noqa: E402
from wyrocznia import probe as P  # noqa: E402
from wyrocznia.utils import git_commit, load_config, resolve_path, write_meta  # noqa: E402

PRE = ["pre_s0", "pre_s1", "pre_s2"]
RAND = ["rand_s0", "rand_s1", "rand_s2"]
BASELINES = ["baseline_trinuc", "baseline_kmer"]
POOLS = ["down", "site"]
GENE_BAR = 0.564  # planka „liczba wariantów genu” (e3-metrics)


def to_jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer, np.bool_)):
        return obj.item()
    return obj


def fmt(r: dict[str, Any], lo: str = "ci_low", hi: str = "ci_high") -> str:
    return f"{r['delta']:+.4f} [{r[lo]:+.4f}; {r[hi]:+.4f}]"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--force", action="store_true", help="policz wszystkie sondy od nowa")
    args = ap.parse_args()

    cfg = load_config(args.config)
    pp = P.probe_params(cfg)
    s_main = pd.read_parquet(resolve_path(cfg, "processed") / "S_main.parquet")
    ids = s_main["variation_id"].to_numpy()
    feat_root = resolve_path(cfg, "features")
    results = resolve_path(cfg, "results")
    out_dir = results / "probe"
    out_dir.mkdir(parents=True, exist_ok=True)
    commit = git_commit()

    # --- 1. sondy ---------------------------------------------------------------------------------
    keys = [(b, None, None) for b in BASELINES] + [
        (m, pool, l) for m in PRE + RAND for pool in POOLS for l in range(A.N_LAYERS)]
    state_path = out_dir / "run_state.json"
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    todo = P.pending_runs(out_dir, keys, pp["C_grid"], state, force=args.force)
    print(f"Siatka C: {pp['C_grid']}  ·  sond do policzenia: {len(todo)} z {len(keys)}")
    t_all = time.perf_counter()
    for i, (feat, pool, layer) in enumerate(todo, 1):
        t0 = time.perf_counter()
        X = P.load_features(feat_root / feat, "S_main", ids, pool=pool, layer=layer)
        r = P.run_probe(X, s_main["label"], s_main["gene"], s_main["fold"], ids=ids, cfg=cfg)
        P.save_oof(r, out_dir, feat, pool, layer)
        P.update_summary(out_dir / "summary.csv", P.summary_row(r, feat, pool, layer, git_commit=commit))
        P.mark_done(state, feat, pool, layer, pp["C_grid"])
        state_path.write_text(json.dumps(state, indent=1))
        s = r.summary
        tag = feat if pool is None else f"{feat} {pool} L{layer}"
        edge = f"  C na krawędzi: {s['C_edge_folds']}/5" if s["C_edge_folds"] else ""
        print(f"  [{i}/{len(todo)}] {tag:<22} AUC {s['auc']:.4f} [{s['ci_low']:.4f}; {s['ci_high']:.4f}]"
              f"  ({time.perf_counter() - t0:.0f} s){edge}", flush=True)
    print(f"Sondy: {time.perf_counter() - t_all:.0f} s")

    # --- 2. macierz AUC z bootstrapu ------------------------------------------------------------------
    scores: dict[str, np.ndarray] = {}
    for feat, pool, layer in keys:
        oof = pd.read_parquet(out_dir / P.oof_filename(feat, pool, layer))
        if not np.array_equal(oof["variation_id"].to_numpy(), ids):
            raise ValueError(f"{feat} {pool} L{layer}: kolejność OOF ≠ S_main")
        scores[feat if pool is None else A.column_name(feat, pool, layer)] = oof["score"].to_numpy()
    for m in PRE + RAND:
        d = feat_root / m
        if not np.array_equal(np.load(d / "S_main_ids.npy"), ids):
            raise ValueError(f"{m}: kolejność LLR ≠ S_main")
        llr = np.load(d / "S_main_llr.npy")
        scores[A.llr_column(m, "site")] = -llr[:, 0]  # wynik = −LLR (§11.3)
        scores[A.llr_column(m, "seq")] = -llr[:, 1]
    t0 = time.perf_counter()
    st = M.stats_params(cfg)
    bm = A.boot_auc_matrix(s_main["label"], scores, s_main["gene"], n_boot=st["n_boot"], seed=st["seed"])
    print(f"Macierz AUC z bootstrapu: {len(bm.names)} metod × {bm.n_boot} powtórzeń ({time.perf_counter() - t0:.0f} s)")

    # --- 3. analiza ---------------------------------------------------------------------------------------------
    h1 = {pool: A.h1_analysis(bm, PRE, RAND, pool) for pool in POOLS}
    h2 = A.h2_analysis(bm, PRE, RAND, "down", trinuc="baseline_trinuc")
    llr = A.llr_analysis(bm, PRE, RAND)
    summary = pd.read_csv(out_dir / "summary.csv")

    def C_mode(models: list[str], layer: int) -> float:
        rows = summary[(summary["features"].isin(models)) & (summary["pool"] == "down")
                       & (summary["layer"].astype(float) == layer)]
        return A.mode_C(float(c) for cs in rows["C_per_fold"] for c in str(cs).split())

    sel = {
        "rule": f"argmax średniego AUC 3 sond (down, warstwy 0–6); remis ≤ {A.LAYER_TOL} → najwcześniejsza; "
                "C = moda z foldów i seedów, remis → mniejsze (plan D3)",
        "pre": {"layer": h1["down"]["selected_layer"], "pool": "down",
                "C": C_mode(PRE, h1["down"]["selected_layer"]),
                "mean_auc": h1["down"]["mean_auc_pre"][h1["down"]["selected_layer"]]},
        "rand_own_best": {"layer": h1["down"]["selected_layer_rand"], "pool": "down",
                          "C": C_mode(RAND, h1["down"]["selected_layer_rand"]),
                          "mean_auc": h1["down"]["mean_auc_rand"][h1["down"]["selected_layer_rand"]]},
        "note": "kandydat do prereg — prereg.json zapisuje osobna zmiana e4-prereg",
    }
    baselines = {b: {"auc": bm.point[b], "ci": [float(v) for v in np.nanpercentile(bm.column(b), [2.5, 97.5])]}
                 for b in BASELINES}
    report = {"h1": h1, "h2": h2, "llr": llr, "baselines": baselines, "layer_selection": sel,
              "n": int(len(s_main)), "n_genes": int(s_main["gene"].nunique()),
              "n_boot": bm.n_boot, "boot_seed": bm.seed, "C_grid": pp["C_grid"], "git_commit": commit}
    (out_dir / "h1_h2.json").write_text(json.dumps(to_jsonable(report), indent=1, ensure_ascii=False))
    (out_dir / "layer_selection.json").write_text(json.dumps(to_jsonable(sel), indent=1, ensure_ascii=False))

    # --- 4. T2, F1, meta -----------------------------------------------------------------------------------------
    tables = results / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    summary.to_csv(tables / "T2_probe.csv", index=False)
    curves = {pool: A.layer_curves(bm, PRE, RAND, pool) for pool in POOLS}
    plots.plot_f1(curves, {"trinukleotyd": bm.point["baseline_trinuc"], "k-mery": bm.point["baseline_kmer"],
                           "liczba wariantów genu": GENE_BAR},
                  n=len(s_main), n_genes=s_main["gene"].nunique(), out_dir=results / "figures")
    write_meta(out_dir, cfg, extra={"script": "07b_layers_s.py", "n_methods": len(bm.names)})

    # --- wydruk --------------------------------------------------------------------------------------------------------
    d = h1["down"]
    print("\nŚrednie AUC (down):  warstwa  " + "  ".join(f"L{l}" for l in range(A.N_LAYERS)))
    print("  pre  " + "  ".join(f"{v:.3f}" for v in d["mean_auc_pre"]))
    print("  rand " + "  ".join(f"{v:.3f}" for v in d["mean_auc_rand"]))
    for b, v in baselines.items():
        print(f"  {b}: {v['auc']:.4f} [{v['ci'][0]:.4f}; {v['ci'][1]:.4f}]")
    print("\nH1 (down), Δ = śr. AUC(pre_k) − AUC(rand_k), jednoczesny CI 95%:")
    for row in d["curve"]:
        print(f"  L{row['layer']}: {fmt(row, 'sim_ci_low', 'sim_ci_high')}  p_adj {row['p_adj']:.3f}  "
              f"Δ_k {[round(x, 4) for x in row['delta_k']]}  {row['label']}" + ("  [SD seedów > SE]" if row["seed_flag"] else ""))
    print(f"  L0 (kontrola ujemna): {fmt(d['l0_control'])}" + ("  ⚠ FLAGA |Δ0| ≥ 0,01" if d["l0_control"]["flag"] else "  OK"))
    print(f"  (i)  warstwa {d['summary_i']['layer']}: {fmt(d['summary_i'])}  {d['summary_i']['label']} (lekko optymistyczne)")
    print(f"  (ii) najlepsze vs najlepsze: {fmt(d['summary_ii'])}  {d['summary_ii']['label']}")
    print(f"  → pretraining pomaga (jednoczesny CI > 0 na którejś warstwie): {'TAK' if d['pretraining_helps'] else 'NIE'}")
    print(f"\nH2 (down), warstwa {h2['layer']} vs L0:")
    for s in h2["per_seed"]:
        print(f"  {s['model']}: {fmt(s)}  {s['label']}")
    print(f"  wszystkie CI > 0: {h2['all_ci_positive']}; wtórnie vs trinuc: {fmt(h2['secondary_vs_trinuc'])} "
          f"{h2['secondary_vs_trinuc']['label']}; p Holma {[round(p, 4) for p in h2['p_holm']]}")
    print(f"  kontrola L0 pre − rand: {h2['l0_check']['pre_minus_rand']:+.4f}" + ("  ⚠ FLAGA" if h2["l0_check"]["flag"] else "  OK"))
    print("\nZero-shot LLR (AUC wyniku −LLR, średnia ± SD seedów):")
    for g in ("pre", "rand"):
        for kind, ssum in llr["summary"][g].items():
            print(f"  {g} {kind}: {ssum['mean']:.4f} ± {ssum['sd']:.4f}")
    print(f"\nKandydat do prereg: warstwa {sel['pre']['layer']} (down), C = {sel['pre']['C']:g}; "
          f"rand na swojej: warstwa {sel['rand_own_best']['layer']}, C = {sel['rand_own_best']['C']:g}")


if __name__ == "__main__":
    main()
