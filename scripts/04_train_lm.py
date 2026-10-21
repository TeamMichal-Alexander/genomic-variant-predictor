#!/usr/bin/env python
"""Pretraining DNA-GPT na genomie GRCh38 (TECHNICAL §9).

Wejście:  data/genome/*.npy
Wyjście:  checkpoints/<tag>/step_<n>.pt, log.csv, meta.json

Krok = `train.batch_size` okien (64) w mikropartiach po `train.micro_batch` (16) — akumulacja
gradientu, bo partia 64 × 512 nie mieści się w 8 GB RAM. Po treningu skrypt wypisuje kontrole
z §9.5 i szacowany czas pełnego treningu; niczego sam nie zmienia (decyzje → dziennik).

Przykłady:
    # trening próbny (800 kroków): czy strata spada, ile s/krok
    python scripts/04_train_lm.py --config configs/default.yaml --tag smoke --seed 0 --smoke

    # pełny pretraining na noc (caffeinate: Mac nie zaśnie; zamknij Jupyter/VS Code)
    caffeinate -i python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0

    # model losowy: ta sama inicjalizacja co pre_s0, 0 kroków
    python scripts/04_train_lm.py --config configs/default.yaml --tag rand_s0 --seed 0 --random

    # wznowienie przerwanego treningu
    python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0 \\
        --resume checkpoints/pre_s0/step_8000.pt
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia.genome import load_genome  # noqa: E402
from wyrocznia.train_lm import MAX_HOURS, summarize_log, train  # noqa: E402
from wyrocznia.utils import get_device, load_config, resolve_path, write_meta  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--tag", required=True, help="nazwa przebiegu, np. pre_s0, rand_s0, smoke")
    ap.add_argument("--seed", type=int, required=True, help="ustala inicjalizację i kolejność danych (§9.3)")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--smoke", action="store_true", help="trening próbny: train.smoke_steps kroków")
    mode.add_argument("--random", action="store_true", help="model losowy: 0 kroków, sama inicjalizacja")
    ap.add_argument("--resume", type=Path, help="checkpoint, od którego wznowić")
    args = ap.parse_args()
    if args.random and args.resume:
        ap.error("--random nie łączy się z --resume")

    cfg = load_config(args.config)
    t = cfg["train"]
    steps = 0 if args.random else int(t["smoke_steps"] if args.smoke else t["steps"])
    out_dir = resolve_path(cfg, "checkpoints") / args.tag
    device = get_device()
    accum = int(t["batch_size"]) // int(t["micro_batch"])
    print(f"Przebieg {args.tag}: seed {args.seed}, {steps} kroków, urządzenie {device}, "
          f"partia {t['batch_size']} = {accum} × {t['micro_batch']}")

    print("Wczytuję genom (mmap)...")
    genome = load_genome(resolve_path(cfg, "genome"), cfg["data"]["chroms"])

    write_meta(out_dir, cfg, extra={
        "script": "04_train_lm.py", "tag": args.tag, "seed": args.seed, "steps": steps,
        "mode": "random" if args.random else "smoke" if args.smoke else "full",
        "micro_batch": int(t["micro_batch"]), "accum": accum,
        "resumed_from": str(args.resume) if args.resume else None,
    })
    last = train(cfg, genome, out_dir, seed=args.seed, steps=steps, device=device, resume=args.resume)
    print(f"Ostatni checkpoint: {last}")
    if steps == 0:
        return

    # Kontrole poprawności z §9.5 — tylko komunikaty.
    s = summarize_log(out_dir / "log.csv", full_steps=int(t["steps"]))
    ln4, ln5 = math.log(4), math.log(int(cfg["model"]["vocab_size"]))
    print("\nKontrole §9.5:")
    print(f"  strata val po kroku 1:  {s['first_val']:.4f}   (oczekiwane ≈ ln 5 = {ln5:.3f})")
    print(f"  strata val na końcu:    {s['final_val']:.4f}   (ln 4 = {ln4:.3f}; powinno być wyraźnie niżej)")
    print(f"  strata train na końcu:  {s['final_train']:.4f}")
    if s["final_val"] >= ln4 - 0.005:
        print("  UWAGA: brak spadku poniżej ~1,38 — możliwy błąd (przesunięcie celu, maska uwagi); "
              "przy krótkim treningu sprawdź, czy model nie stoi jeszcze na plateau ln 4.")
    print(f"  mediana czasu kroku:    {s['median_sec']:.3f} s")
    print(f"  szacunek {t['steps']} kroków: {s['est_hours']:.1f} h")
    if s["est_hours"] > MAX_HOURS:
        print(f"  UWAGA: > {MAX_HOURS:.0f} h — §9.5: rozważcie 8 000 kroków; decyzja zespołu → docs/dziennik.md")


if __name__ == "__main__":
    main()
