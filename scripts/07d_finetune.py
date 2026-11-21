#!/usr/bin/env python
"""Dostrajanie obciętego modelu DNA na S_main (OpenSpec e5-finetune, plan: design.md FT1–FT7).

Tryby:
  --measure   pomiar czasu (kroki uczenia + ewaluacja) → prognoza dla pre + rand i liczba epok wg
              reguły FT4; zapis results/finetune/measure.json; bez liczenia AUC;
  (domyślnie) pełne dostrajanie pre_s0 i rand_s0 (5 foldów genowych), analiza F1–F3, zapis
              results/finetune/{oof_ft_*.parquet, finetune.json, meta.json}, results/tables/T4_finetune.csv.
              Liczba epok z measure.json (jeśli brak — najpierw pomiar).

Czyta wyłącznie S_main, okna S i checkpointy — nic ze zbioru T. Status: eksploracyjne, 1 seed.

Przykłady:
    python scripts/07d_finetune.py --config configs/default.yaml --measure
    python scripts/07d_finetune.py --config configs/default.yaml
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

from wyrocznia import combined as CB  # noqa: E402
from wyrocznia import finetune as FT  # noqa: E402
from wyrocznia import metrics as M  # noqa: E402
from wyrocznia import probe as P  # noqa: E402
from wyrocznia.extract import latest_checkpoint  # noqa: E402
from wyrocznia.utils import REPO_ROOT, get_device, git_commit, load_config, resolve_path, write_meta  # noqa: E402


def measure(p, make_model, windows, alt, s_main, device, n_models):
    """Czas kroku uczenia i ewaluacji jednej pary → prognoza i liczba epok wg FT4."""
    y = s_main["label"].to_numpy().astype(np.int64)
    tr, va, _ = FT.fold_split(s_main["fold"].to_numpy(), 0)
    model = make_model().to(device)
    rng = np.random.default_rng(0)
    FT.train_fold(model, windows, alt, y, tr, va, p, 1, device, rng, log=lambda s: None, max_steps=3)  # rozgrzanie
    r = FT.train_fold(model, windows, alt, y, tr, va, p, 1, device, rng, log=lambda s: None,
                      max_steps=int(p["measure_steps"]))
    sec_step = r["seconds"] / r["steps"]
    idx = va[:max(int(p["eval_pairs"]) * 8, 1)]
    t0 = time.perf_counter()
    FT.predict(model, windows, alt, idx, int(p["eval_pairs"]), device)
    sec_pair = (time.perf_counter() - t0) / len(idx)
    fc = {e: FT.forecast_hours(sec_step, sec_pair, s_main["fold"].to_numpy(), e, p, n_models)
          for e in sorted({int(x) for x in p["fallback_epochs"]} | {int(p["max_epochs"])})}
    epochs = FT.choose_epochs(lambda e: fc[e], float(p["budget_hours"]), p["fallback_epochs"])
    return {"sec_per_step": sec_step, "sec_per_eval_pair": sec_pair, "forecast_hours": fc,
            "budget_hours": float(p["budget_hours"]), "epochs": epochs, "device": device}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--measure", action="store_true", help="tylko pomiar czasu i wybór liczby epok (FT4)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    p = FT.finetune_params(cfg)
    st = M.stats_params(cfg)
    device = get_device()
    processed, results = resolve_path(cfg, "processed"), resolve_path(cfg, "results")
    out_dir = REPO_ROOT / p["out_dir"]
    out_dir.mkdir(parents=True, exist_ok=True)
    s_main = pd.read_parquet(processed / "S_main.parquet")
    windows = np.load(processed / "windows_S.npy", mmap_mode="r")
    alt = np.load(processed / "alt_S.npy")
    if not (len(s_main) == len(windows) == len(alt)):
        raise ValueError("S_main, windows_S i alt_S mają różne długości")
    var_index = int(cfg["data"]["var_index"])
    ckpt_root = resolve_path(cfg, "checkpoints")

    def maker(tag):
        ck = latest_checkpoint(ckpt_root / tag)
        return lambda: FT.build_ft_model(ck, cfg, tag, int(p["n_blocks"]), var_index, int(p["seed"]))[0]

    meas_path = out_dir / "measure.json"
    if args.measure or not meas_path.exists():
        print(f"Pomiar czasu na {device} ({p['measure_steps']} kroków)…", flush=True)
        meas = measure(p, maker(p["models"][0]), windows, alt, s_main, device, len(p["models"]))
        meas_path.write_text(json.dumps(meas, indent=1))
        print(f"  {meas['sec_per_step']:.2f} s/krok, {meas['sec_per_eval_pair'] * 1000:.1f} ms/para ewaluacji")
        for e, h in meas["forecast_hours"].items():
            print(f"  prognoza {e} epok: {h:.1f} h (budżet {meas['budget_hours']:g} h)")
        print(f"  → liczba epok wg FT4: {meas['epochs']}")
        if args.measure:
            return
    meas = json.loads(meas_path.read_text())
    epochs = meas["epochs"]
    if epochs is None:
        sys.exit("Żadna liczba epok nie mieści się w budżecie — decyzja zespołu (FT4).")

    oofs, info = {}, {}
    for tag in p["models"]:
        short = tag.split("_")[0]
        print(f"\n=== Dostrajanie {tag}: {p['n_blocks']} bloki, {epochs} epok, {device} ===", flush=True)
        t0 = time.perf_counter()
        oof, inf = FT.run_model_cv(maker(tag), windows, alt, s_main, p, epochs, device,
                                   ckpt_dir=ckpt_root / f"ft_{tag}", log=lambda s: print(s, flush=True))
        oofs[short] = oof
        info[short] = {**inf, "source": tag, "n_blocks": int(p["n_blocks"]), "epochs": epochs,
                       "seconds": time.perf_counter() - t0}
        oof.to_parquet(out_dir / f"oof_ft_{short}.parquet", index=False)  # zapis od razu (gdyby drugi model padł)

    # --- analiza ---
    ids = s_main["variation_id"].to_numpy()
    scores = {"ft_pre": oofs["pre"]["score"].to_numpy(), "ft_rand": oofs["rand"]["score"].to_numpy()}
    rule = CB.read_layer_rule(results / "probe" / "layer_selection.json")
    pool, layer = rule["pre"]
    refs = {"probe": results / "probe" / P.oof_filename(p["models"][0], pool, layer),
            "trinuc": results / "probe" / P.oof_filename("baseline_trinuc"),
            "C_0": results / "probe" / "combined" / "oof_C_0.parquet"}
    for name, path in refs.items():
        if path.exists():
            o = pd.read_parquet(path)
            if not np.array_equal(o["variation_id"].to_numpy(), ids):
                raise ValueError(f"{path.name}: kolejność ≠ S_main")
            scores[name] = o["score"].to_numpy()
    tri = CB.trinuc_class(P.load_features(resolve_path(cfg, "features") / "baseline_trinuc", "S_main", ids))
    an = FT.analyze(s_main["label"], s_main["gene"], s_main["fold"], scores, tri, st["n_boot"], st["seed"])
    report = {"plan": "openspec/changes/e5-finetune/design.md (commit 07c8c26), status: eksploracyjne, 1 seed",
              "epochs": epochs, "measure": meas, "analysis": an, "runs": info, "git_commit": git_commit()}
    FT.save_results(out_dir, results / "tables", oofs, report, FT.t4_rows(info, an))
    write_meta(out_dir, cfg, extra={"script": "07d_finetune.py", "device": device, "epochs": epochs})

    print("\nAUC:")
    for n, a in an["auc"].items():
        print(f"  {n:<8} {a['auc']:.4f} [{a['ci_low']:.4f}; {a['ci_high']:.4f}]")
    f = lambda d: f"{d['delta']:+.4f} [{d['ci_low']:+.4f}; {d['ci_high']:+.4f}] → {d['label']}"
    print(f"F2 FT(pre) − FT(rand): {f(an['F2'])}")
    if "F1" in an:
        print(f"F1 FT(pre) − sonda pre: {f(an['F1'])}")
    for ref, d in an["F3"].items():
        print(f"F3 FT(pre) − {ref}: {f(d)}")
    for n in ("ft_pre", "ft_rand"):
        print(f"  {n}: wewnątrz genów {an['within_gene'][n]['auc']:.4f}, wewnątrz klas trinuc × fold "
              f"{an['within_trinuc_fold'][n]['auc']:.4f}")
    print(f"Flaga „sygnał genu”: {an['gene_signal_flag']}")


if __name__ == "__main__":
    main()
