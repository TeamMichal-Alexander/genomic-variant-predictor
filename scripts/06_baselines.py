#!/usr/bin/env python
"""Cechy baseline'ów z sekwencji dla S_main i T (TECHNICAL §11.1–11.2).

Wejście:  data/processed/{S_main,T_ids}.parquet, windows_{S,T}.npy, alt_{S,T}.npy
Wyjście:  features/baseline_trinuc/{S_main,T}.npy        (N, 192) uint8
          features/baseline_kmer/{S_main,T}.npz          (N, 5 780) CSR float32
          features/<baseline>/{S_main,T}_ids.npy, feature_names.txt, meta.json

Cechy liczone są wyłącznie z sekwencji — bez etykiet. Dla T nie dotykamy etykiet (§13).

Przykład:
    python scripts/06_baselines.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from wyrocznia import baselines as B  # noqa: E402
from wyrocznia.utils import load_config, resolve_path, write_meta  # noqa: E402

#: zbiór → (tabela wariantów, przyrostek plików okien)
SETS = {"S_main": ("S_main.parquet", "S"), "T": ("T_ids.parquet", "T")}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    processed = resolve_path(cfg, "processed")
    features = resolve_path(cfg, "features")
    kp = B.baseline_params(cfg)
    out = {"baseline_trinuc": features / "baseline_trinuc", "baseline_kmer": features / "baseline_kmer"}
    for d in out.values():
        d.mkdir(parents=True, exist_ok=True)

    stats: dict[str, dict] = {"baseline_trinuc": {}, "baseline_kmer": {}}
    for set_name, (table, suffix) in SETS.items():
        ids = pd.read_parquet(processed / table, columns=["variation_id"])["variation_id"].to_numpy()
        windows = np.load(processed / f"windows_{suffix}.npy")
        alt = np.load(processed / f"alt_{suffix}.npy")
        if not (len(ids) == len(windows) == len(alt)):
            raise ValueError(f"{set_name}: niezgodne długości tabeli ({len(ids)}), okien ({len(windows)}) i ALT ({len(alt)})")
        print(f"{set_name}: {len(ids)} wariantów")

        t0 = time.perf_counter()
        X_tri = B.trinuc_features(windows, alt)
        np.save(out["baseline_trinuc"] / f"{set_name}.npy", X_tri)
        np.save(out["baseline_trinuc"] / f"{set_name}_ids.npy", ids)
        stats["baseline_trinuc"][set_name] = {"shape": list(X_tri.shape)}
        print(f"  trinukleotyd: {X_tri.shape}  ({time.perf_counter() - t0:.1f} s)")

        t0 = time.perf_counter()
        X_k = B.kmer_features(windows, alt, **kp)
        sp.save_npz(out["baseline_kmer"] / f"{set_name}.npz", X_k)
        np.save(out["baseline_kmer"] / f"{set_name}_ids.npy", ids)
        stats["baseline_kmer"][set_name] = {"shape": list(X_k.shape), "nnz": int(X_k.nnz)}
        print(f"  k-mery:       {X_k.shape}, niezerowych {X_k.nnz:,}  ({time.perf_counter() - t0:.1f} s)")

    names = {"baseline_trinuc": B.trinuc_feature_names(),
             "baseline_kmer": B.kmer_feature_names(kp["delta_k"], kp["comp_k"])}
    for name, d in out.items():
        (d / "feature_names.txt").write_text("\n".join(names[name]) + "\n")
        write_meta(d, cfg, extra={"script": "06_baselines.py", "baseline": name,
                                  "n_features": len(names[name]), "sets": stats[name], "params": kp})
    print("Gotowe.")


if __name__ == "__main__":
    main()
