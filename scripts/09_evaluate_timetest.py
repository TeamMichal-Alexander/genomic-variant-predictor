#!/usr/bin/env python
"""Ewaluacja testu czasowego na zbiorze T (OpenSpec e9-evaluate-t, TECHNICAL §13.5).

JEDYNY skrypt z odczytem `data/sealed/` (TECHNICAL §13.2). Dwa tryby:

  --rehearsal   próba na S_main: ta sama funkcja ewaluacji na zapisanych wynikach walidacji
                krzyżowej; NIE otwiera pliku etykiet T; wynik w results/timetest/rehearsal_eval/
  --unseal      tryb właściwy: po kontrolach (tag `predictions-sealed`, plik predykcji równy wersji
                pod tagiem i manifestowi, niezmieniona prerejestracja i aneks, suma SHA-256 pliku
                etykiet) czyta etykiety 2026 i liczy wszystko, co zapisano w results/prereg.json
                i w aneksie. Uruchamiać TYLKO na wyraźną prośbę zespołu (CLAUDE.md, zasada 1).

  --select-mutagenesis   wybór 20 wariantów do mutagenezy (§15) według reguły z configu; te same
                kontrole dostępu; zapisuje results/mutagenesis/selected.csv i nie nadpisuje go

Ewaluacja niczego nie uczy i nie czyta cech modeli. Każde uruchomienie dopisuje wiersz do
dziennika uruchomień.

Przykłady:
    python scripts/09_evaluate_timetest.py --config configs/default.yaml --rehearsal
    python scripts/09_evaluate_timetest.py --config configs/default.yaml --unseal
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from wyrocznia import baselines as B  # noqa: E402
from wyrocznia import combined as CB  # noqa: E402
from wyrocznia import evaluate as EV  # noqa: E402
from wyrocznia import metrics as M  # noqa: E402
from wyrocznia import plots as PL  # noqa: E402
from wyrocznia import probe as P  # noqa: E402
from wyrocznia import timetest as TT  # noqa: E402
from wyrocznia.utils import REPO_ROOT, git_commit, load_config, resolve_path, sha256_file, write_meta  # noqa: E402

PREDICTIONS_TAG = "predictions-sealed"
LABELS_FILE = "T_labels_SEALED.parquet"
LABELS_SHA_KEY = "sealed_labels_sha256"
AUC_TOL = 1e-9


def plans(cfg: dict) -> tuple[dict, dict, dict]:
    t = TT.timetest_params(cfg)
    prereg = json.loads((REPO_ROOT / t["prereg_json"]).read_text())
    addendum = json.loads((REPO_ROOT / t["addendum_json"]).read_text())
    return t, prereg, addendum


def report(res: dict, dist, pred: pd.DataFrame, y: np.ndarray, prereg: dict, p: dict, out_dir: Path,
           tables_dir: Path, figures_dir: Path, info: dict, title: str) -> None:
    labels = {m: v["label"] for m, v in prereg["methods"].items()}
    paths = EV.save_report(res, out_dir, tables_dir, p["table"], p["run_log"], info, labels)
    h_main = next(h for h in res["hypotheses"] if h["method"] == prereg["primary"] and h["comparator"] == EV.CHANCE)
    rocs = EV.roc_points(pred, y, list(p["roc_methods"]), labels)
    figs = PL.plot_f3(rocs, dist, h_main["auc"], h_main["p_used"], res["n"], res["n_B"], res["n_P"], figures_dir,
                      name=p["figure"], title=title)
    print(f"\nN = {res['n']} ({res['n_B']} B / {res['n_P']} P), genów {res['n_genes']}")
    print("\nMetody (AUC [CI 95%]):")
    for m, r in res["methods"].items():
        print(f"  {m:<12} {r['auc']:.4f} [{r['ci_low']:.4f}; {r['ci_high']:.4f}]")
    print("\nHipotezy:")
    for h in res["hypotheses"]:
        stat = f"AUC {h['auc']:.4f}" if "auc" in h else f"Δ {h['delta']:+.4f}"
        ph = f", p_Holm {h['p_holm']:.3g}" if "p_holm" in h else ""
        flag = "  [test i CI rozbieżne]" if h.get("ci_disagrees") else ""
        print(f"  {h['id']:<5} {stat} [{h['ci_low']:+.4f}; {h['ci_high']:+.4f}]  "
              f"p {'<' if h['p_is_floor'] else ''}{h['p_used']:.3g}{ph}  → {h['verdict']}{flag}")
    print(f"\nZapisano: {paths['metrics']}, {paths['table']}, {figs[0]}")


def run_rehearsal(cfg: dict) -> None:
    """Próba na S_main — bez żadnego odczytu pliku etykiet T."""
    p, st = EV.eval_params(cfg), M.stats_params(cfg)
    t, prereg, addendum = plans(cfg)
    specs = TT.probe_specs(prereg, addendum)
    processed, feat_root = resolve_path(cfg, "processed"), resolve_path(cfg, "features")
    probe_dir = resolve_path(cfg, "results") / "probe"
    s_main = pd.read_parquet(processed / "S_main.parquet")
    ids = s_main["variation_id"].to_numpy()
    seeds = list(prereg["seeds"])
    llr_method = next((n for n, m in prereg["methods"].items() if not m["probe"]), None)
    llr = TT.zero_shot(feat_root, "pre", seeds, "S_main", ids) if llr_method else None
    pred = EV.rehearsal_predictions(specs, s_main, probe_dir, llr, llr_method)
    tri = CB.trinuc_class(P.load_features(feat_root / cfg["abs_readout"]["trinuc_features"], "S_main", ids))
    res, dist = EV.evaluate(pred, s_main["label"].to_numpy(), s_main["stars"].to_numpy(), tri, prereg, addendum, st,
                            extra_pairs=p["descriptive_pairs"], allow_missing_varsplit=True)

    # kontrola twarda: AUC każdego seeda = wynik zapisany przy walidacji krzyżowej (design E9)
    src = cfg["prereg"]["sources"]
    summary = pd.read_csv(REPO_ROOT / src["summary"])
    states = {k: json.loads((REPO_ROOT / src[k]).read_text()) for k in ("combined", "abs")}
    states["grid"] = [float(x) for x in cfg["probe"]["C_grid"]]
    worst, checked = 0.0, 0
    for spec in specs:
        if spec["train"] != "S_main":
            continue
        got = (res["methods"][spec["name"]] if spec["name"] in res["methods"]
               else res["sensitivity"]["site"]["methods"][spec["name"]])
        vals = got.get("per_seed_auc") or [got["auc"]]
        for seed, a in zip(spec["seeds"], vals):
            worst = max(worst, abs(a - TT.reference_auc(spec, seed, summary, states)))
            checked += 1
    w4 = [h for h in res["hypotheses"] if h["comparator"] == EV.CHANCE and h["direction"] == "less"]
    checks = {"auc_checked": checked, "auc_max_abs_diff": worst, "auc_ok": bool(worst <= AUC_TOL),
              "lower_tail_ok": all(h["direction_ok"] and h["p_used"] < 0.01 for h in w4)}
    res["rehearsal_checks"] = checks
    out = REPO_ROOT / p["rehearsal_dir"]
    report(res, dist, pred, s_main["label"].to_numpy(), prereg, p, out, out, out,
           {"mode": "rehearsal (S_main, OOF)", "inputs": {t["prereg_json"]: sha256_file(REPO_ROOT / t["prereg_json"]),
                                                          t["addendum_json"]: sha256_file(REPO_ROOT / t["addendum_json"])}},
           "PRÓBA na S_main (predykcje OOF) — to nie jest wynik testu czasowego")
    print(f"\nKontrole próby: AUC {checked} sond zgodne z walidacją krzyżową do {worst:.2g} "
          f"({'OK' if checks['auc_ok'] else 'BŁĄD'}); ogon dolny {'OK' if checks['lower_tail_ok'] else 'BŁĄD'}")
    if not (checks["auc_ok"] and checks["lower_tail_ok"]):
        sys.exit(1)


def run_unseal(cfg: dict) -> None:
    """Tryb właściwy: kontrole dostępu, odczyt etykiet 2026, ewaluacja, raport."""
    p, st = EV.eval_params(cfg), M.stats_params(cfg)
    t, prereg, addendum = plans(cfg)
    labels_path = resolve_path(cfg, "sealed") / LABELS_FILE
    data_manifest = json.loads(resolve_path(cfg, "manifest").read_text())
    try:
        EV.check_access(REPO_ROOT, PREDICTIONS_TAG,
                        [(p["predictions"], PREDICTIONS_TAG), (t["prereg_json"], t["prereg_tag"]),
                         (t["addendum_json"], t["addendum_tag"])],
                        p["predictions"], p["manifest"], labels_path, data_manifest.get(LABELS_SHA_KEY))
    except (PermissionError, FileNotFoundError, RuntimeError) as e:
        sys.exit(f"BŁĄD (etykiety nieotwarte): {e}")
    pred = pd.read_parquet(REPO_ROOT / p["predictions"])
    y, stars = EV.align_labels(pred, pd.read_parquet(labels_path))
    processed = resolve_path(cfg, "processed")
    t_ids = pd.read_parquet(processed / "T_ids.parquet")["variation_id"].to_numpy()
    if not np.array_equal(t_ids, pred["variation_id"].to_numpy()):
        sys.exit("BŁĄD: kolejność wariantów w pliku predykcji różni się od listy T")
    tri = CB.trinuc_class(B.trinuc_features(np.load(processed / "windows_T.npy"), np.load(processed / "alt_T.npy")))
    res, dist = EV.evaluate(pred, y, stars, tri, prereg, addendum, st, extra_pairs=p["descriptive_pairs"])
    results = resolve_path(cfg, "results")
    out = REPO_ROOT / p["out_dir"]
    report(res, dist, pred, y, prereg, p, out, results / "tables", results / "figures",
           {"mode": "unseal (T)", "predictions_tag": PREDICTIONS_TAG,
            "inputs": {p["predictions"]: sha256_file(REPO_ROOT / p["predictions"]),
                       t["prereg_json"]: sha256_file(REPO_ROOT / t["prereg_json"]),
                       t["addendum_json"]: sha256_file(REPO_ROOT / t["addendum_json"]),
                       "labels": data_manifest[LABELS_SHA_KEY]}},
           "F3. Test czasowy: historyczne VUS")
    write_meta(out / "eval_meta", cfg, extra={"script": "09_evaluate_timetest.py", "mode": "unseal"})


def run_select(cfg: dict) -> None:
    """Wybór wariantów do mutagenezy (TECHNICAL §15; OpenSpec e10-mutagenesis-figures, design M1).

    Te same kontrole dostępu co w trybie właściwym; reguła wyboru jest w `mutagenesis.select_variants`.
    Istniejącej listy nie nadpisuje.
    """
    from wyrocznia import mutagenesis as MU

    p, mp = EV.eval_params(cfg), MU.mut_params(cfg)
    t, prereg, _ = plans(cfg)
    out = REPO_ROOT / mp["selected"]
    if out.exists():
        sys.exit(f"BŁĄD: {out} już istnieje — listy wybranych wariantów nie nadpisuję")
    labels_path = resolve_path(cfg, "sealed") / LABELS_FILE
    data_manifest = json.loads(resolve_path(cfg, "manifest").read_text())
    try:
        EV.check_access(REPO_ROOT, PREDICTIONS_TAG,
                        [(p["predictions"], PREDICTIONS_TAG), (t["prereg_json"], t["prereg_tag"]),
                         (t["addendum_json"], t["addendum_tag"])],
                        p["predictions"], p["manifest"], labels_path, data_manifest.get(LABELS_SHA_KEY))
    except (PermissionError, FileNotFoundError, RuntimeError) as e:
        sys.exit(f"BŁĄD (etykiety nieotwarte): {e}")
    pred = pd.read_parquet(REPO_ROOT / p["predictions"])
    y, _ = EV.align_labels(pred, pd.read_parquet(labels_path))
    main = prereg["primary"]
    t_ids = pd.read_parquet(resolve_path(cfg, "processed") / "T_ids.parquet")
    if not np.array_equal(t_ids["variation_id"].to_numpy(), pred["variation_id"].to_numpy()):
        sys.exit("BŁĄD: kolejność wariantów w pliku predykcji różni się od listy T")
    table = t_ids.assign(**{f"pred_{main}": pred[f"pred_{main}"].to_numpy(),
                            f"score_{main}": pred[f"score_{main}"].to_numpy()})
    sel = MU.select_variants(table, y, pred[f"pred_{main}"].to_numpy(), list(mp["classes"]),
                             int(mp["n_per_class"]), int(mp["seed"]))
    out.parent.mkdir(parents=True, exist_ok=True)
    sel.to_csv(out, index=False)
    run = {"date": datetime.now().isoformat(timespec="seconds"), "git_commit": git_commit(),
           "mode": "select-mutagenesis (T)", "n_selected": int(len(sel)), "seed": int(mp["seed"])}
    with open(REPO_ROOT / p["out_dir"] / p["run_log"], "a", encoding="utf-8") as f:
        f.write(json.dumps(run, ensure_ascii=False) + "\n")
    print(sel[["variation_id", "gene", "category", "label_2026", f"pred_{main}", f"score_{main}"]].to_string(index=False))
    print(f"\nZapisano {out.relative_to(REPO_ROOT)}: {len(sel)} wariantów, {sel['gene'].nunique()} genów")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--rehearsal", action="store_true", help="próba na S_main (bez etykiet T)")
    g.add_argument("--unseal", action="store_true", help="tryb właściwy: odczyt etykiet T po kontrolach")
    g.add_argument("--select-mutagenesis", action="store_true",
                   help="wybór wariantów do mutagenezy (§15): odczyt etykiet T po tych samych kontrolach")
    args = ap.parse_args()
    cfg = load_config(args.config)
    if args.rehearsal:
        run_rehearsal(cfg)
    elif args.unseal:
        run_unseal(cfg)
    else:
        run_select(cfg)


if __name__ == "__main__":
    main()
