#!/usr/bin/env python
"""Wykresy F2, F4, F5 (OpenSpec e10-mutagenesis-figures, TECHNICAL §16).

F2  krzywe ROC na S_main — z zapisanych predykcji OOF (wynik uśredniony po seedach)
F4  macierze pomyłek metody głównej dla S_main i T — z zapisanych wyników zbiorczych (bez etykiet T)
F5  krzywe uczenia 3 modeli po pretrainingu — z logów treningu; dane zapisywane w results/tables/,
    żeby wykres dało się odtworzyć bez katalogu checkpoints/

Przykład:
    python scripts/11_figures.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pandas as pd  # noqa: E402

from wyrocznia import evaluate as EV  # noqa: E402
from wyrocznia import plots as PL  # noqa: E402
from wyrocznia import timetest as TT  # noqa: E402
from wyrocznia.utils import REPO_ROOT, load_config, resolve_path  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    args = ap.parse_args()
    cfg = load_config(args.config)
    ev, fg, t = EV.eval_params(cfg), cfg["figures"], TT.timetest_params(cfg)
    out = REPO_ROOT / fg["out_dir"]
    prereg = json.loads((REPO_ROOT / t["prereg_json"]).read_text())
    addendum = json.loads((REPO_ROOT / t["addendum_json"]).read_text())
    labels = {m: v["label"] for m, v in prereg["methods"].items()}
    main_m = prereg["primary"]
    reh = json.loads((REPO_ROOT / ev["rehearsal_dir"] / "metrics.json").read_text())

    # --- F2 ---
    s_main = pd.read_parquet(resolve_path(cfg, "processed") / "S_main.parquet")
    seeds = list(prereg["seeds"])
    llr_m = next((n for n, m in prereg["methods"].items() if not m["probe"]), None)
    llr = TT.zero_shot(resolve_path(cfg, "features"), "pre", seeds, "S_main", s_main["variation_id"].to_numpy())
    pred = EV.rehearsal_predictions(TT.probe_specs(prereg, addendum), s_main, resolve_path(cfg, "results") / "probe",
                                    llr, llr_m)
    y = s_main["label"].to_numpy()
    rocs = EV.roc_points(pred, y, list(ev["roc_methods"]), labels)
    for m, r in rocs.items():
        if abs(r["auc"] - reh["methods"][m]["auc"]) > 1e-9:
            sys.exit(f"BŁĄD: AUC metody {m} na F2 różni się od zapisanego wyniku próby ewaluacji")
    f2 = PL.plot_f2(rocs, len(y), int((y == 0).sum()), int((y == 1).sum()), out)
    print(f"F2: {f2[0].relative_to(REPO_ROOT)} ({len(rocs)} krzywych, AUC zgodne z próbą ewaluacji)")

    # --- F4 ---
    real = json.loads((REPO_ROOT / ev["out_dir"] / "metrics.json").read_text())
    mats = {"S_main (predykcje OOF)": reh["methods"][main_m]["confusion"],
            "T (historyczne VUS)": real["methods"][main_m]["confusion"]}
    for (name, m), n in zip(mats.items(), (reh["n"], real["n"])):
        if sum(map(sum, m)) != n:
            sys.exit(f"BŁĄD: suma macierzy pomyłek {name} ≠ liczność zbioru")
    f4 = PL.plot_f4(mats, out, method=labels[main_m])
    print(f"F4: {f4[0].relative_to(REPO_ROOT)}")

    # --- F5 ---
    data_path = REPO_ROOT / fg["f5_data"]
    ckpt = resolve_path(cfg, "checkpoints")
    logs = {m: ckpt / m / "log.csv" for m in fg["f5_models"]}
    if all(p.exists() for p in logs.values()):
        data = PL.learning_curve_data({m: pd.read_csv(p) for m, p in logs.items()}, fg["f5_smooth"], fg["f5_every"])
        data_path.parent.mkdir(parents=True, exist_ok=True)
        data.to_csv(data_path, index=False)
        src = "logi treningu"
    elif data_path.exists():
        data, src = pd.read_csv(data_path), "zapisane dane"
    else:
        sys.exit("BŁĄD: brak logów treningu i brak zapisanych danych krzywych uczenia")
    f5 = PL.plot_f5(data, out, smooth=int(fg["f5_smooth"]))
    last = data.dropna(subset=["val_loss"]).groupby("model")["val_loss"].last()
    print(f"F5: {f5[0].relative_to(REPO_ROOT)} ({src}; końcowa strata walidacyjna: "
          + ", ".join(f"{m} {v:.4f}" for m, v in last.items()) + ")")


if __name__ == "__main__":
    main()
