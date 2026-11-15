#!/usr/bin/env python
"""Ekstrakcja reprezentacji (Δ ALT − REF, warstwy 0–6) i zero-shot LLR (TECHNICAL §10, §11.3).

Wejście:  checkpoints/<model>/step_<n>.pt (najwyższy krok), data/processed/{S_main,T_ids}.parquet,
          windows_{S,T}.npy, alt_{S,T}.npy
Wyjście:  features/<model>/<zbiór>_{down,site}.npy  (N, 7, 256) float16
          features/<model>/<zbiór>_llr.npy           (N, 2) float32: [LLR_site, LLR_seq] (surowe)
          features/<model>/<zbiór>_ids.npy, meta.json (checkpoint + SHA-256, max |Δ| przed wariantem)

Dla T liczymy tylko cechy z sekwencji — etykiet T nie dotykamy (§13).

Przykłady:
    python scripts/05_extract.py --config configs/default.yaml                     # 6 modeli × S_main, T
    python scripts/05_extract.py --config configs/default.yaml --models rand_s0 --sets T
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wyrocznia import extract as E  # noqa: E402
from wyrocznia.utils import get_device, load_config, resolve_path  # noqa: E402
from wyrocznia.windows import window_size  # noqa: E402

DEFAULT_MODELS = ["pre_s0", "pre_s1", "pre_s2", "rand_s0", "rand_s1", "rand_s2"]
#: zbiór → (tabela wariantów, przyrostek plików okien)
SETS = {"S_main": ("S_main.parquet", "S"), "T": ("T_ids.parquet", "T")}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--models", nargs="+", default=DEFAULT_MODELS, help="tagi modeli w checkpoints/")
    ap.add_argument("--sets", nargs="+", default=list(SETS), choices=list(SETS), help="zbiory wariantów")
    args = ap.parse_args()

    cfg = load_config(args.config)
    device = get_device()
    _, var_index = window_size(cfg)
    batch_pairs = int(cfg["extract"]["batch_pairs"])
    processed = resolve_path(cfg, "processed")
    print(f"Urządzenie {device}, partia {batch_pairs} par, wariant na indeksie {var_index}")

    data = {}
    for set_name in args.sets:
        table, suffix = SETS[set_name]
        ids = pd.read_parquet(processed / table, columns=["variation_id"])["variation_id"].to_numpy()
        windows = np.load(processed / f"windows_{suffix}.npy")
        alt = np.load(processed / f"alt_{suffix}.npy")
        if not (len(ids) == len(windows) == len(alt)):
            raise ValueError(f"{set_name}: niezgodne długości tabeli, okien i ALT")
        data[set_name] = (ids, windows, alt)

    for tag in args.models:
        ckpt = E.latest_checkpoint(resolve_path(cfg, "checkpoints") / tag)
        model, info = E.load_model(ckpt, cfg, tag=tag, device=device)
        out_dir = resolve_path(cfg, "features") / tag
        print(f"\n{tag}: {ckpt.name} (krok {info['step']})")
        sets_info = {}
        for set_name, (ids, windows, alt) in data.items():
            t0 = time.perf_counter()

            def progress(done: int, total: int, _t0: float = t0, _s: str = set_name) -> None:
                if done == total or done % (batch_pairs * 100) < batch_pairs:
                    print(f"\r  {_s}: {done}/{total} ({100 * done / total:.0f}%, {time.perf_counter() - _t0:.0f} s)",
                          end="", flush=True)

            res = E.extract_pairs(model, windows, alt, var_index, batch_pairs, progress=progress)
            E.save_extraction(out_dir, set_name, res, ids)
            sec = time.perf_counter() - t0
            sets_info[set_name] = {"n": int(len(ids)), "causal_max": res.causal_max, "seconds": round(sec, 1)}
            print(f"\n  {set_name}: max |Δ| przed wariantem = {res.causal_max:.2e}  "
                  f"(LLR_site średnio {res.llr[:, 0].mean():+.3f}, LLR_seq {res.llr[:, 1].mean():+.3f})")
        E.write_extraction_meta(out_dir, cfg, info, sets_info)
    print("\nGotowe.")


if __name__ == "__main__":
    main()
