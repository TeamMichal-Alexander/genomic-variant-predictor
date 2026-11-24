#!/usr/bin/env python
"""Predykcje dla zbioru T (OpenSpec e8-predict-t, TECHNICAL §13.4).

Etapy (każdy osobno, w tej kolejności):
  addendum   aneks do prerejestracji: parametry analiz wrażliwości, kontrole, zasady (bez hipotez)
  features   cechy: stany bezwzględne dla T (6 modeli) oraz zbiór dodatkowy X = S_all minus S_main
             (okna, Δ down warstwa metody głównej, trinuc, k-mery) do podziału wariantowego
  rehearsal  próba generalna: ten sam kod przewiduje każdy fold S_main ze stałym C z prerejestracji
  predict    sondy końcowe na całym S_main (i S_all w podziale wariantowym) → wyniki dla T

Skrypt nie czyta etykiet T — korzysta tylko z okien, identyfikatorów i cech. Etap `predict`
nie nadpisuje istniejącego pliku predykcji: liczy ponownie i porównuje sumy SHA-256.

Przykłady:
    python scripts/08_predict_timetest.py --config configs/default.yaml --stage addendum --dry-run
    python scripts/08_predict_timetest.py --config configs/default.yaml --stage features
    python scripts/08_predict_timetest.py --config configs/default.yaml --stage rehearsal
    python scripts/08_predict_timetest.py --config configs/default.yaml --stage predict
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from wyrocznia import absread as R  # noqa: E402
from wyrocznia import baselines as B  # noqa: E402
from wyrocznia import combined as CB  # noqa: E402
from wyrocznia import probe as P  # noqa: E402
from wyrocznia import timetest as TT  # noqa: E402
from wyrocznia.utils import (REPO_ROOT, get_device, git_commit, load_config, resolve_path, sha256_file,  # noqa: E402
                             write_meta)

STAGES = ("addendum", "features", "rehearsal", "predict")
FEATURE_FILES = ("{s}_down.npy", "{s}_site.npy", "{s}_llr.npy", "{s}_ids.npy", "{s}_abs_ref.npy", "{s}_abs_alt.npy",
                 "{s}_abs_ids.npy", "{s}.npy", "{s}.npz")


def stage_addendum(cfg: dict, dry_run: bool) -> None:
    try:
        _, text = TT.run_addendum(cfg, REPO_ROOT, dry_run=dry_run)
    except FileExistsError as e:
        sys.exit(f"BŁĄD: {e}")
    print(text)
    p = cfg["timetest"]
    print("(podgląd — nic nie zapisano)" if dry_run else f"Zapisano: {p['addendum_json']}, {p['addendum_md']}")


def context(cfg: dict) -> dict:
    """Wspólne dane etapów: aneks, prerejestracja, tabele, reguła warstwy, lista sond."""
    p = TT.timetest_params(cfg)
    add_path = REPO_ROOT / p["addendum_json"]
    if not add_path.exists():
        sys.exit(f"BŁĄD: brak aneksu {add_path} — najpierw etap `addendum`")
    for rel, tag in ((p["prereg_json"], p["prereg_tag"]), (p["addendum_json"], p["addendum_tag"])):
        if not TT.file_matches_tag(rel, tag, REPO_ROOT):
            sys.exit(f"BŁĄD: {rel} na dysku różni się od wersji pod tagiem `{tag}`")
    prereg = json.loads((REPO_ROOT / p["prereg_json"]).read_text())
    addendum = json.loads(add_path.read_text())
    return {"p": p, "prereg": prereg, "addendum": addendum, "processed": resolve_path(cfg, "processed"),
            "feat_root": resolve_path(cfg, "features"), "out_dir": REPO_ROOT / p["out_dir"], "extra": p["extra_set"],
            "rule": CB.read_layer_rule(REPO_ROOT / cfg["combined"]["layer_rule"]),
            "specs": TT.probe_specs(prereg, addendum)}


def stage_features(cfg: dict) -> None:
    import torch  # noqa: F401  (ekstrakcja wymaga modelu)

    from wyrocznia import extract as E
    from wyrocznia.genome import load_genome
    from wyrocznia.windows import check_windows_against_table, extract_windows

    c = context(cfg)
    processed, feat_root, extra = c["processed"], c["feat_root"], c["extra"]
    device, var_index = get_device(), int(cfg["data"]["var_index"])
    ckpt_root, batch = resolve_path(cfg, "checkpoints"), int(cfg["extract"]["batch_pairs"])
    a = R.abs_params(cfg)
    layers = R.model_layers(REPO_ROOT / a["layer_rule"], a["seeds"])
    main_layer = int(c["prereg"]["layer"])
    tables = TT.load_tables(processed)
    t_ids, x = tables["T"]["variation_id"].to_numpy(), tables["X"]
    x_ids = x["variation_id"].to_numpy()

    # --- zbiór dodatkowy X: okna (z kontrolą REF) ---
    wx, ax = processed / f"windows_{extra}.npy", processed / f"alt_{extra}.npy"
    if not (wx.exists() and ax.exists()):
        genome = load_genome(resolve_path(cfg, "genome"), cfg["data"]["chroms"])
        win, alt = extract_windows(x, genome, cfg)
        check_windows_against_table(win, x, cfg)
        np.save(wx, win)
        np.save(ax, alt)
        print(f"{extra}: okna {win.shape} zapisane ({(win.nbytes + alt.nbytes) / 1024**2:.1f} MB)", flush=True)
    win_x, alt_x = np.load(wx), np.load(ax)
    if not (len(win_x) == len(alt_x) == len(x)):
        sys.exit("BŁĄD: okna zbioru dodatkowego mają inną długość niż tabela")

    # --- baseline'y dla X ---
    for name, fn, save in (("baseline_trinuc", lambda: B.trinuc_features(win_x, alt_x), "npy"),
                           ("baseline_kmer", lambda: B.kmer_features(win_x, alt_x, **B.baseline_params(cfg)), "npz")):
        d = feat_root / name
        f = d / f"{extra}.{save}"
        if f.exists() and (d / f"{extra}_ids.npy").exists():
            continue
        X = fn()
        sp.save_npz(f, X) if save == "npz" else np.save(f, X)
        np.save(d / f"{extra}_ids.npy", x_ids)
        print(f"{extra}: {name} {X.shape}", flush=True)

    # --- modele: stany bezwzględne T + Δ down zbioru X ---
    win_t, alt_t = np.load(processed / "windows_T.npy", mmap_mode="r"), np.load(processed / "alt_T.npy")
    for tag, layer in layers.items():
        fd = feat_root / tag
        need_t = not R.abs_done(fd, "T")
        xf = TT.extra_block_path(fd, extra, "down", main_layer)
        need_x = not (xf.exists() and (fd / f"{extra}_ids.npy").exists())
        if not (need_t or need_x):
            print(f"{tag}: cechy gotowe (pomijam)")
            continue
        model, info = E.load_model(E.latest_checkpoint(ckpt_root / tag), cfg, tag=tag, device=device)
        if need_t:
            t0 = time.perf_counter()
            res = R.extract_abs(model, win_t, alt_t, var_index, layer, a["offsets"], batch)
            diff = R.site_check(R.site_delta(res, a["offsets"]), P.load_features(fd, "T", t_ids, pool="site", layer=layer))
            meta = {"set": "T", "layer": layer, "offsets": list(a["offsets"]), "checkpoint": info,
                    "causal_max": res["causal_max"], "site_max_diff": diff, "device": device,
                    "seconds": time.perf_counter() - t0, "git_commit": git_commit()}
            R.save_abs(fd, res, t_ids, meta, "T")
            print(f"{tag}: T stany L{layer}, {meta['seconds']:.0f} s, causal_max {res['causal_max']:.2g}, "
                  f"maks. różnica site {diff:.2g}", flush=True)
        if need_x:
            t0 = time.perf_counter()
            res = E.extract_pairs(model, win_x, alt_x, var_index, batch)
            block = res.down[:, main_layer].astype(np.float16)
            if not np.isfinite(block).all():
                sys.exit(f"BŁĄD: {tag}: wartości nieskończone w cechach zbioru {extra}")
            np.save(xf, block)
            np.save(fd / f"{extra}_ids.npy", x_ids)
            print(f"{tag}: {extra} Δ down L{main_layer} {block.shape}, {time.perf_counter() - t0:.0f} s, "
                  f"causal_max {res.causal_max:.2g}", flush=True)
            del res
        del model
    print("Cechy gotowe.")


def load_states(cfg: dict, prereg: dict) -> tuple[pd.DataFrame, dict]:
    src = cfg["prereg"]["sources"]
    states = {k: json.loads((REPO_ROOT / src[k]).read_text()) for k in ("combined", "abs")}
    states["grid"] = [float(x) for x in cfg["probe"]["C_grid"]]
    return pd.read_csv(REPO_ROOT / src["summary"]), states


def stage_rehearsal(cfg: dict) -> None:
    c = context(cfg)
    out = c["out_dir"]
    out.mkdir(parents=True, exist_ok=True)
    summary, states = load_states(cfg, c["prereg"])
    tol = float(c["addendum"]["rehearsal"]["tolerance"])
    print(f"Próba generalna na S_main (próg {tol:.3f}):", flush=True)
    t0 = time.perf_counter()
    res = TT.run_rehearsal(c["specs"], TT.load_tables(c["processed"]), c["feat_root"], cfg, c["rule"], c["extra"],
                           summary, states, tol, log=lambda s: print(s, flush=True))
    res.update(git_commit=git_commit(), seconds=round(time.perf_counter() - t0, 1),
               note="sond podziału wariantowego nie da się sprawdzić tą próbą (brak odniesienia z walidacji krzyżowej)")
    (out / "rehearsal.json").write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n")
    bad = [r["name"] for r in res["methods"] if not r["ok"]]
    print(f"\nPróba generalna: {'ZALICZONA' if res['passed'] else 'NIEZALICZONA — ' + ', '.join(bad)}")
    if not res["passed"]:
        sys.exit(1)


def input_files(feat_root: Path, extra: str, layer: int) -> dict[str, Path]:
    files = {}
    for d in sorted(p for p in feat_root.iterdir() if p.is_dir()):
        for s in ("S_main", "T", extra):
            for pat in FEATURE_FILES:
                f = d / pat.format(s=s)
                if f.exists():
                    files[str(f.relative_to(REPO_ROOT))] = f
        f = TT.extra_block_path(d, extra, "down", layer)
        if f.exists():
            files[str(f.relative_to(REPO_ROOT))] = f
    return files


def stage_predict(cfg: dict) -> None:
    c = context(cfg)
    try:
        prereg, addendum, reh = TT.gate(cfg, REPO_ROOT)
    except (FileNotFoundError, ValueError) as e:
        sys.exit(f"BŁĄD: {e}")
    out, feat_root = c["out_dir"], c["feat_root"]
    tables = TT.load_tables(c["processed"])
    seeds = list(prereg["seeds"])
    llr = next((n for n, m in prereg["methods"].items() if not m["probe"]), None)
    print("Sondy końcowe i wyniki dla T:", flush=True)
    t0 = time.perf_counter()
    df, coefs, obs = TT.predict_all(c["specs"], tables, feat_root, cfg, c["rule"], c["extra"], llr, seeds,
                                    log=lambda s: print(s, flush=True))
    missing = [x for x in TT.expected_columns(c["specs"], llr, seeds) if x not in df.columns]
    if missing:
        sys.exit(f"BŁĄD: w pliku predykcji brakuje kolumn {missing}")
    pred_path = out / "predictions.parquet"
    if pred_path.exists():
        with tempfile.TemporaryDirectory() as tmp:
            again = Path(tmp) / "predictions.parquet"
            df.to_parquet(again, index=False)
            same = sha256_file(again) == sha256_file(pred_path)
        if not same:
            sys.exit("BŁĄD: ponowne uruchomienie dało inny plik predykcji niż zapisany (suma SHA-256) — pliku nie zmieniam")
        print(f"\nPlik predykcji już istnieje i jest IDENTYCZNY z ponownym wyliczeniem ({sha256_file(pred_path)[:16]}…).")
        return
    df.to_parquet(pred_path, index=False)
    TT.save_models(coefs, out / "models")
    ids_s, ids_t = tables["S_main"]["variation_id"].to_numpy(), tables["T"]["variation_id"].to_numpy()
    obs["trinuc_shift"] = TT.trinuc_shift(feat_root, cfg["abs_readout"]["trinuc_features"], ids_s, ids_t)
    obs["note"] = "obserwacje — tylko do raportu, nie zmieniają metody (aneks, p. 6)"
    (out / "checks.json").write_text(json.dumps(obs, indent=1, ensure_ascii=False) + "\n")
    files = input_files(feat_root, c["extra"], int(prereg["layer"]))
    for rel in (c["p"]["prereg_json"], c["p"]["addendum_json"]):
        files[rel] = REPO_ROOT / rel
    params = [{k: s.get(k) for k in ("name", "kind", "C", "train", "group", "layer", "pool", "set", "blocks", "seeds")}
              for s in c["specs"]]
    m = TT.write_manifest(out, pred_path, files, params,
                          {"n": int(len(df)), "n_columns": int(df.shape[1]), "columns": list(df.columns),
                           "rehearsal_passed": bool(reh["passed"]), "n_models": len(coefs),
                           "seconds": round(time.perf_counter() - t0, 1)})
    write_meta(out, cfg, extra={"script": "08_predict_timetest.py", "stage": "predict"})
    print(f"\nZapisano {pred_path.relative_to(REPO_ROOT)}: {df.shape[0]} wierszy × {df.shape[1]} kolumn, "
          f"SHA-256 {m['predictions']['sha256'][:16]}…, {len(coefs)} sond, {m['seconds']:.0f} s")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--stage", required=True, choices=STAGES, help="etap do wykonania")
    ap.add_argument("--dry-run", action="store_true", help="tylko podgląd (etap addendum)")
    args = ap.parse_args()
    cfg = load_config(args.config)
    if args.stage == "addendum":
        stage_addendum(cfg, args.dry_run)
    elif args.stage == "features":
        stage_features(cfg)
    elif args.stage == "rehearsal":
        stage_rehearsal(cfg)
    else:
        stage_predict(cfg)


if __name__ == "__main__":
    main()
