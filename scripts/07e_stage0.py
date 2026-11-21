#!/usr/bin/env python
"""Etap 0: sondy na rozszerzonym odczycie reprezentacji (OpenSpec e6-stage0-probes, design S1–S7).

Kroki (każdy pomija gotowe wyniki):
  1. ekstrakcja nowych bloków (near, rc_site, rc_down, rc_llr) dla 6 modeli, warstwa z reguły D3,
     z kontrolą zgodności Δ w pozycji wariantu z istniejącymi cechami `site`;
  2. 24 sondy rejestru Z1–Z4 × 6 modeli (protokół §12 bez zmian);
  3. analiza G1–G3, reguła S5, diagnostyka D-trinuc i D-LLR → results/probe/stage0/stage0.json,
     results/tables/T5_stage0.csv, meta.json.

Czyta wyłącznie S_main — nic ze zbioru T. Status: eksploracyjne.

Przykłady:
    python scripts/07e_stage0.py --config configs/default.yaml --extract-only
    python scripts/07e_stage0.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wyrocznia import combined as CB  # noqa: E402
from wyrocznia import extract as E  # noqa: E402
from wyrocznia import metrics as M  # noqa: E402
from wyrocznia import probe as P  # noqa: E402
from wyrocznia import stage0 as S  # noqa: E402
from wyrocznia.utils import REPO_ROOT, get_device, git_commit, load_config, resolve_path, write_meta  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--extract-only", action="store_true", help="tylko ekstrakcja nowych bloków (krok 1)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    p = S.stage0_params(cfg)
    st = M.stats_params(cfg)
    device = get_device()
    processed, results = resolve_path(cfg, "processed"), resolve_path(cfg, "results")
    feat_root, ckpt_root = resolve_path(cfg, "features"), resolve_path(cfg, "checkpoints")
    out_dir = REPO_ROOT / p["out_dir"]
    var_index = int(cfg["data"]["var_index"])
    s_main = pd.read_parquet(processed / "S_main.parquet")
    ids = s_main["variation_id"].to_numpy()
    layers = S.model_layers(REPO_ROOT / p["layer_rule"], p["seeds"])

    # --- 1. ekstrakcja ---
    windows = np.load(processed / "windows_S.npy", mmap_mode="r")
    alt = np.load(processed / "alt_S.npy")
    if not (len(s_main) == len(windows) == len(alt)):
        raise ValueError("S_main, windows_S i alt_S mają różne długości")
    for tag, layer in layers.items():
        fd = feat_root / tag
        if S.ext_done(fd):
            print(f"{tag}: nowe bloki gotowe (pomijam)")
            continue
        ckpt = E.latest_checkpoint(ckpt_root / tag)
        model, info = E.load_model(ckpt, cfg, tag=tag, device=device)
        t0 = time.perf_counter()
        res = S.extract_extended(model, windows, alt, var_index, layer, p["near_offsets"],
                                 int(cfg["extract"]["batch_pairs"]))
        old_site = P.load_features(fd, "S_main", ids, pool="site", layer=layer)
        diff = S.site_check(res["site_fwd"], old_site)
        meta = {"layer": layer, "near_offsets": list(p["near_offsets"]), "checkpoint": info,
                "causal_max": res["causal_max"], "site_max_diff": diff, "device": device,
                "seconds": time.perf_counter() - t0, "git_commit": git_commit()}
        S.save_extended(fd, res, ids, meta)
        print(f"{tag}: L{layer}, {meta['seconds']:.0f} s, causal_max {res['causal_max']:.2g}, "
              f"maks. różnica site {diff:.2g}", flush=True)
        del model
    if args.extract_only:
        return

    # --- 2. sondy ---
    print(f"\nSondy rejestru {list(p['attempts'])} × {len(layers)} modeli:", flush=True)
    scores = S.run_attempts(p, layers, feat_root, s_main, out_dir, cfg, log=lambda x: print(x, flush=True))

    # --- 3. analiza ---
    y, genes, folds = s_main["label"].to_numpy(), s_main["gene"].to_numpy(), s_main["fold"].to_numpy()
    probe_dir = results / "probe"

    def oof(name):
        o = pd.read_parquet(probe_dir / name)
        if not np.array_equal(o["variation_id"].to_numpy(), ids):
            raise ValueError(f"{name}: kolejność ≠ S_main")
        return o["score"].to_numpy()

    rule = CB.read_layer_rule(REPO_ROOT / p["layer_rule"])
    pool, lp = rule["pre"]
    down = {f"pre_s{k}": oof(P.oof_filename(f"pre_s{k}", pool, lp)) for k in p["seeds"]}
    trinuc = oof(P.oof_filename("baseline_trinuc"))
    tri = CB.trinuc_class(P.load_features(feat_root / "baseline_trinuc", "S_main", ids))
    an = S.analyze(y, genes, folds, scores, list(p["attempts"]), p["seeds"], down, trinuc, tri,
                   st["n_boot"], st["seed"], float(p["min_gain"]), float(p["alpha"]))
    llr = {m: {"fwd": np.load(feat_root / m / "S_main_llr.npy")[:, 0],
               "rc": np.load(S.ext_paths(feat_root / m)["rc_llr"])} for m in layers}
    diag = {"trinuc": S.diag_trinuc(y, genes, folds, tri, st["n_boot"], st["seed"]),
            "llr": S.diag_llr(y, genes, folds, llr, tri, st["n_boot"], st["seed"])}
    report = {"plan": "openspec/changes/e6-stage0-probes/design.md (commit 15a05fd), status: eksploracyjne",
              "layers": layers, "attempts": p["attempts"], "analysis": an, "diagnostics": diag,
              "n": int(len(s_main)), "git_commit": git_commit()}
    S.save_results(out_dir, results / "tables", report, S.t5_rows(an, p))
    write_meta(out_dir, cfg, extra={"script": "07e_stage0.py", "device": device})

    # --- wydruk ---
    ref = an["reference"]
    print(f"\nOdniesienie: sonda down {ref['down_pre']['auc']:.4f}, trinuc {ref['trinuc']['auc']:.4f}")
    f = lambda d: f"{d['delta']:+.4f} [{d['ci_low']:+.4f}; {d['ci_high']:+.4f}] {d['label']}"
    for z, r in an["attempts"].items():
        print(f"{z}: pre {r['auc_pre']['auc']:.4f}, rand {r['auc_rand']['auc']:.4f}, "
              f"wewn. trinuc pre {r['within_trinuc']['pre']['auc']:.4f}")
        print(f"   G1 − down   {f(r['G1'])}  p_Holm {r['G1']['p_holm']:.3g}")
        print(f"   G2 − trinuc {f(r['G2'])}")
        print(f"   G3 pre−rand {f(r['G3'])}")
    d = an["decision"]
    print(f"\nZ* = {d['best']} → {d['verdict']}; przegania trinuc: {d['beats_trinuc']} "
          f"(zawyżenie zwycięzcy ≈ {d['winner_inflation']:.4f})")
    print("\nDiagnostyka trinuc (AUC OOF częstości klasy):")
    for g, a in diag["trinuc"].items():
        print(f"  {g:<16} {a['auc']:.4f} [{a['ci_low']:.4f}; {a['ci_high']:.4f}]")
    print("Diagnostyka LLR (+LLR, średnio seedy):")
    for k, a in diag["llr"].items():
        print(f"  {k:<9} {a['auc']:.4f} [{a['ci_low']:.4f}; {a['ci_high']:.4f}]  wewn. trinuc {a['within_trinuc']:.4f}")


if __name__ == "__main__":
    main()
