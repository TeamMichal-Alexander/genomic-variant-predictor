#!/usr/bin/env python
"""Sondy łączone i analiza przyrostu informacji na S_main (OpenSpec e4-combined, plan: design.md P1–P8).

Kroki:
  1. sondy zestawów B_k, C_k, D0, D_k (bloki cech połączone kolumnowo; A z istniejącej sondy trinuc);
  2. Q1 = C − A, Q2 = C − B (Holm), Q3 = D − D0 (wtórne) na wspólnym bootstrapie po genach;
  3. AUC wewnątrz klas trinukleotydu na istniejących OOF (pre, rand, k-mery, trinuc = kontrola 0,5);
  4. zapis: results/probe/combined/{oof_*.parquet, combined.json, meta.json}, results/tables/T3_combined.csv.

Warstwy pre/rand z results/probe/layer_selection.json (reguła D3). Czyta wyłącznie S_main i features/ —
nic ze zbioru T. Status wyników: eksploracyjne (wyniki pojedynczych sond były znane przed planem).

Przykłady:
    python scripts/07c_combined.py --config configs/default.yaml
    python scripts/07c_combined.py --config configs/default.yaml --force   # policz sondy od nowa
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from wyrocznia import combined as CB  # noqa: E402
from wyrocznia.utils import REPO_ROOT, git_commit, load_config, resolve_path, write_meta  # noqa: E402


def fmt(q: dict) -> str:
    return f"{q['delta']:+.4f} [{q['ci_low']:+.4f}; {q['ci_high']:+.4f}]"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--force", action="store_true", help="policz sondy łączone od nowa")
    args = ap.parse_args()

    cfg = load_config(args.config)
    c = CB.combined_params(cfg)
    s_main = pd.read_parquet(resolve_path(cfg, "processed") / "S_main.parquet")
    results = resolve_path(cfg, "results")
    out_dir = REPO_ROOT / c["out_dir"]
    print(f"S_main: {len(s_main)} wariantów · wyniki → {out_dir}")
    rep = CB.run_combined(cfg, s_main, resolve_path(cfg, "features"), results / "probe", out_dir,
                          results / "tables", REPO_ROOT / c["layer_rule"], commit=git_commit(), force=args.force)
    write_meta(out_dir, cfg, extra={"script": "07c_combined.py", "sets": list(rep["sets"])})

    inc, w = rep["incremental"], rep["within_trinuc"]
    print("\nAUC zestawów:")
    for n, a in inc["auc"].items():
        print(f"  {n:<5} {a['auc']:.4f} [{a['ci_low']:.4f}; {a['ci_high']:.4f}]   {' + '.join(rep['sets'][n])}")
    print("\nPrzyrost (Δ = średnia seedów, CI 95%):")
    for q in ("Q1", "Q2", "Q3"):
        r = inc[q]
        extra = f"p_Holm {r['p_holm']:.3f}" if "p_holm" in r else "wtórne"
        print(f"  {q} {r['question']}: {fmt(r)}  Δ_k {[round(x, 4) for x in r['delta_k']]}  {extra}  → {r['label']}")
    print("\nAUC wewnątrz klas trinukleotydu:")
    for n, a in w["per_method"].items():
        print(f"  {n:<20} {a['auc']:.4f} [{a['ci_low']:.4f}; {a['ci_high']:.4f}]  "
              f"klasy {a['n_groups_used']} (pominięte {a['n_groups_skipped']}), par {a['n_pairs']:.0f}")
    pr = w["pre_minus_rand"]
    print(f"  pre − rand: {fmt(pr)}  → {pr['label']}")
    if rep["probe_seconds"]:
        print("\nCzas sond [s]: " + ", ".join(f"{k} {v:.0f}" for k, v in rep["probe_seconds"].items()))


if __name__ == "__main__":
    main()
