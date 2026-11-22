#!/usr/bin/env python
"""Odczyt bezwzględnych stanów REF/ALT przy wariancie (OpenSpec e7-abs-readout, design R1–R7).

Kroki (każdy pomija gotowe wyniki):
  1. ekstrakcja h(REF), h(ALT) w pozycjach 255–257 dla 6 modeli, warstwa z reguły D3, z kontrolą
     przyczynowości i zgodności ALT − REF w pozycji wariantu z istniejącymi cechami `site`;
  2. sondy rejestru A1–A3 i pomocnicze M, K, W × 6 modeli (protokół §12; W z siatką rozszerzoną);
  3. analiza P1–P3, seedy niewidziane, reguła R5 → results/probe/abs/abs.json,
     results/tables/T6_abs_readout.csv, meta.json.

Czyta wyłącznie S_main — nic ze zbioru T. Status: eksploracyjne.

Przykłady:
    python scripts/07f_abs_readout.py --config configs/default.yaml --extract-only
    python scripts/07f_abs_readout.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wyrocznia import absread as R  # noqa: E402
from wyrocznia import combined as CB  # noqa: E402
from wyrocznia import extract as E  # noqa: E402
from wyrocznia import metrics as M  # noqa: E402
from wyrocznia import probe as P  # noqa: E402
from wyrocznia.utils import REPO_ROOT, get_device, git_commit, load_config, resolve_path, write_meta  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--extract-only", action="store_true", help="tylko ekstrakcja stanów (krok 1)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    p = R.abs_params(cfg)
    st = M.stats_params(cfg)
    device = get_device()
    processed, results = resolve_path(cfg, "processed"), resolve_path(cfg, "results")
    feat_root, ckpt_root = resolve_path(cfg, "features"), resolve_path(cfg, "checkpoints")
    out_dir = REPO_ROOT / p["out_dir"]
    var_index = int(cfg["data"]["var_index"])
    s_main = pd.read_parquet(processed / "S_main.parquet")
    ids = s_main["variation_id"].to_numpy()
    layers = R.model_layers(REPO_ROOT / p["layer_rule"], p["seeds"])

    # --- 1. ekstrakcja ---
    windows = np.load(processed / "windows_S.npy", mmap_mode="r")
    alt = np.load(processed / "alt_S.npy")
    if not (len(s_main) == len(windows) == len(alt)):
        raise ValueError("S_main, windows_S i alt_S mają różne długości")
    for tag, layer in layers.items():
        fd = feat_root / tag
        if R.abs_done(fd):
            print(f"{tag}: stany gotowe (pomijam)")
            continue
        model, info = E.load_model(E.latest_checkpoint(ckpt_root / tag), cfg, tag=tag, device=device)
        t0 = time.perf_counter()
        res = R.extract_abs(model, windows, alt, var_index, layer, p["offsets"], int(cfg["extract"]["batch_pairs"]))
        diff = R.site_check(R.site_delta(res, p["offsets"]), P.load_features(fd, "S_main", ids, pool="site", layer=layer))
        meta = {"layer": layer, "offsets": list(p["offsets"]), "checkpoint": info, "causal_max": res["causal_max"],
                "site_max_diff": diff, "device": device, "seconds": time.perf_counter() - t0, "git_commit": git_commit()}
        R.save_abs(fd, res, ids, meta)
        print(f"{tag}: L{layer}, {meta['seconds']:.0f} s, causal_max {res['causal_max']:.2g}, "
              f"maks. różnica site {diff:.2g}", flush=True)
        del model
    if args.extract_only:
        return

    # --- 2. sondy ---
    names = list(p["attempts"]) + list(p["aux"])
    print(f"\nSondy {names} × {len(layers)} modeli:", flush=True)
    scores = R.run_probes(p, layers, feat_root, s_main, out_dir, cfg, log=lambda x: print(x, flush=True))

    # --- 3. analiza ---
    y, genes, folds = s_main["label"].to_numpy(), s_main["gene"].to_numpy(), s_main["fold"].to_numpy()
    probe_dir = results / "probe"

    def oof(path: Path) -> np.ndarray:
        o = pd.read_parquet(path)
        if not np.array_equal(o["variation_id"].to_numpy(), ids):
            raise ValueError(f"{path.name}: kolejność ≠ S_main")
        return o["score"].to_numpy()

    pool, lp = CB.read_layer_rule(REPO_ROOT / p["layer_rule"])["pre"]
    down = {f"pre_s{k}": oof(probe_dir / P.oof_filename(f"pre_s{k}", pool, lp)) for k in p["seeds"]}
    comb = {f"pre_s{k}": oof(REPO_ROOT / cfg["combined"]["out_dir"] / P.oof_filename(f"C_{k}")) for k in p["seeds"]}
    trinuc = oof(probe_dir / P.oof_filename(p["trinuc_features"]))
    tri = CB.trinuc_class(P.load_features(feat_root / p["trinuc_features"], "S_main", ids))
    an = R.analyze(y, genes, folds, scores, p, down, trinuc, comb, tri, st["n_boot"], st["seed"])
    report = {"plan": "openspec/changes/e7-abs-readout/design.md (commit 816e6f8), status: eksploracyjne",
              "layers": layers, "attempts": p["attempts"], "aux": p["aux"], "analysis": an,
              "n": int(len(s_main)), "git_commit": git_commit()}
    R.save_results(out_dir, results / "tables", report, R.t6_rows(an, p))
    write_meta(out_dir, cfg, extra={"script": "07f_abs_readout.py", "device": device})

    # --- wydruk ---
    ref = an["reference"]
    print(f"\nOdniesienie: trinuc {ref['trinuc']['auc']:.4f}, sonda down {ref['down_pre']['auc']:.4f}, "
          f"trinuc + pre down (C) {ref['C_pre']['auc']:.4f}")
    f = lambda d: f"{d['delta']:+.4f} [{d['ci_low']:+.4f}; {d['ci_high']:+.4f}] {d['label']}"
    dec = lambda d: f"wewn. genu {d['within_gene']:.4f}, wewn. trinuc {d['within_trinuc']:.4f}, między klasami {d['between_trinuc']:.4f}"
    for z, r in an["attempts"].items():
        print(f"{z}: pre {r['auc_pre']['auc']:.4f}, rand {r['auc_rand']['auc']:.4f}")
        print(f"   P1 − trinuc   {f(r['P1'])}  p_Holm {r['P1']['p_holm']:.3g}")
        print(f"   P2 pre − rand {f(r['P2'])}")
        print(f"   P3 − down     {f(r['P3'])}")
        u = r["unseen"]
        print(f"   seedy {p['unseen_seeds']}: pre {u['auc_pre']['auc']:.4f}; − trinuc {f(u['P1'])}; pre − rand {f(u['P2'])}")
        print(f"   pre:  {dec(r['decomposition']['pre'])}")
        print(f"   rand: {dec(r['decomposition']['rand'])}")
    d = an["decision"]
    print(f"\nA* = {d['best']} → {d['verdict']} (seedy niewidziane: {d['unseen']['verdict']}; "
          f"zawyżenie zwycięzcy ≈ {d['winner_inflation']:.4f})")
    print("\nSondy pomocnicze:")
    for z, r in an["aux"].items():
        print(f"{z} ({' + '.join(p['aux'][z])}): pre {r['auc_pre']['auc']:.4f}, rand {r['auc_rand']['auc']:.4f}")
        print(f"   pre − rand {f(r['pre_minus_rand'])};  − trinuc {f(r['vs_trinuc'])}")
        if "vs_C" in r:
            print(f"   − C (trinuc + pre down) {f(r['vs_C'])}")
        if "same_blocks_as" in r:
            print(f"   − {r['same_blocks_as']}: pre {f(r['minus_attempt_pre'])}; rand {f(r['minus_attempt_rand'])}")
        print(f"   pre:  {dec(r['decomposition']['pre'])}")


if __name__ == "__main__":
    main()
