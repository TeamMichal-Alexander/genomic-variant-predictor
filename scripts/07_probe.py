#!/usr/bin/env python
"""Sonda na zapisanych cechach S_main (TECHNICAL §12) — baseline'y albo warstwy modelu.

Wejście:  data/processed/S_main.parquet (etykiety, geny, foldy), features/<źródło>/
Wyjście:  results/probe/oof_<źródło>[_<pool>_L<l>].parquet, results/probe/summary.csv, meta.json

summary.csv ma jeden wiersz na (źródło, pool, warstwa); ponowne uruchomienie go zastępuje.

Przykłady:
    python scripts/07_probe.py --config configs/default.yaml --features baseline_trinuc
    python scripts/07_probe.py --config configs/default.yaml --features baseline_kmer
    python scripts/07_probe.py --config configs/default.yaml --features pre_s0 --pool down           # warstwy 0–6
    python scripts/07_probe.py --config configs/default.yaml --features pre_s0 --pool down --layers 4
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from wyrocznia import probe as P  # noqa: E402
from wyrocznia.utils import git_commit, load_config, resolve_path, write_meta  # noqa: E402

N_LAYERS = 7  # h_0 (osadzenie) … h_6 (§8)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--features", required=True, help="katalog w features/, np. baseline_kmer, pre_s0, rand_s1")
    ap.add_argument("--pool", choices=["down", "site"], help="pooling cech modelu (§10); pomiń dla baseline'ów")
    ap.add_argument("--layers", type=int, nargs="+", help="warstwy modelu (domyślnie 0…6)")
    args = ap.parse_args()
    if args.layers and not args.pool:
        ap.error("--layers wymaga --pool (cechy modelu)")

    cfg = load_config(args.config)
    s_main = pd.read_parquet(resolve_path(cfg, "processed") / "S_main.parquet")
    feat_dir = resolve_path(cfg, "features") / args.features
    out_dir = resolve_path(cfg, "results") / "probe"
    commit = git_commit()

    layers = [None] if args.pool is None else (args.layers or list(range(N_LAYERS)))
    print(f"Sonda: {args.features}" + (f", pooling {args.pool}, warstwy {layers}" if args.pool else "")
          + f" · {len(s_main)} wariantów, {s_main['gene'].nunique()} genów")

    rows = []
    for layer in layers:
        t0 = time.perf_counter()
        X = P.load_features(feat_dir, "S_main", s_main["variation_id"], pool=args.pool, layer=layer)
        r = P.run_probe(X, s_main["label"], s_main["gene"], s_main["fold"], ids=s_main["variation_id"], cfg=cfg)
        P.save_oof(r, out_dir, args.features, args.pool, layer)
        row = P.summary_row(r, args.features, args.pool, layer, git_commit=commit)
        P.update_summary(out_dir / "summary.csv", row)
        rows.append(row)
        s = r.summary
        tag = "" if layer is None else f"L{layer}  "
        print(f"  {tag}AUC {s['auc']:.4f} [{s['ci_low']:.4f}; {s['ci_high']:.4f}]  PR-AUC {s['pr_auc']:.4f}  "
              f"macro-F1 {s['macro_f1']:.4f}  C {row['C_per_fold']}  ({time.perf_counter() - t0:.1f} s)")
        if s["n_conv_warnings"]:
            print(f"  UWAGA: {s['n_conv_warnings']} ostrzeżeń o braku zbieżności (max_iter = {cfg['probe']['max_iter']})")

    write_meta(out_dir, cfg, extra={"script": "07_probe.py", "last_run": {
        "features": args.features, "pool": args.pool, "layers": layers}})
    print(f"Zapisano: {out_dir / 'summary.csv'}")


if __name__ == "__main__":
    main()
