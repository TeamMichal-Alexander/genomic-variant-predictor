"""Pretraining DNA-GPT: optymalizator, harmonogram, akumulacja, checkpointy (TECHNICAL §9.2–9.5).

Jeden krok treningu = `batch_size` okien (64), podzielonych na mikropartie po `micro_batch`
(16), bo partia 64 × 512 nie mieści się w 8 GB RAM. Gradienty z mikropartii się sumują,
a strata każdej jest dzielona przez ich liczbę — wynik jest taki sam jak dla jednej partii 64
(model nie ma dropoutu ani BatchNorm, a sampler losuje okna po kolei, więc 4 × 16 to
**te same** 64 okna).

Seed ustala dwie rzeczy (§9.3): wagi początkowe (`set_seed` tuż przed budową modelu) i kolejność
danych (seed samplera). Przebieg z 0 kroków to model losowy `rand_s<k>` — dokładnie ten punkt
startu, od którego trenuje się `pre_s<k>`.

Checkpoint zawiera wszystko, czego potrzeba do wznowienia „bit w bit”: wagi, stan AdamW,
harmonogram, stany generatorów i stan samplera (bez niego wznowiony trening losowałby inne okna).
"""

from __future__ import annotations

import copy
import csv
import math
import os
import random
import time
from pathlib import Path
from typing import Any, Callable

import numpy as np
import torch
import torch.nn as nn
from torch.optim.lr_scheduler import LambdaLR

from .data_lm import LMSampler, val_set_from_config
from .model import DNAGPT, GPTConfig
from .utils import git_commit, set_seed

LOG_COLUMNS = ["step", "train_loss", "val_loss", "lr", "tokens_seen", "sec_per_step"]

#: Kontrole z §9.5: dopuszczalne odchylenie straty na starcie od ln 5 i próg „długiego” treningu.
START_TOL = 0.15
MAX_HOURS = 12.0


def build_model(cfg: dict[str, Any], seed: int) -> DNAGPT:
    """Model z configu z wagami początkowymi ustalonymi przez `seed` (na CPU)."""
    set_seed(seed)  # nic innego nie losuje z torch między tym a inicjalizacją
    return DNAGPT(GPTConfig.from_config(cfg))


def make_optimizer(model: nn.Module, cfg: dict[str, Any]) -> torch.optim.AdamW:
    """AdamW z dwiema grupami: `[decay, bez decay]` (§9.2).

    Decay dostają tylko wagi warstw `nn.Linear`. Osadzenia, LayerNorm i biasy — nie.
    Grupy wyznaczamy po **typie modułu**, a nie regułą „tensor 2D → decay”, bo ta wrzuciłaby
    osadzenia (też 2D) do decay. Głowa ma wagi wspólne z osadzeniem liter, więc to jest
    osadzenie i decay nie dostaje.
    """
    t = cfg["train"]
    emb = {id(m.weight) for m in model.modules() if isinstance(m, nn.Embedding)}
    lin = {id(m.weight) for m in model.modules() if isinstance(m, nn.Linear)} - emb
    params = list(model.parameters())  # każdy tensor raz (wspólny osadzenie/głowa też)
    groups = [
        {"params": [p for p in params if id(p) in lin], "weight_decay": float(t["weight_decay"])},
        {"params": [p for p in params if id(p) not in lin], "weight_decay": 0.0},
    ]
    return torch.optim.AdamW(groups, lr=float(t["lr"]), betas=tuple(t["betas"]))


def lr_at(step: int, cfg: dict[str, Any], total_steps: int) -> float:
    """Współczynnik uczenia w kroku `step` (0-based): rozgrzewka liniowa, potem cosinus do `min_lr`."""
    t = cfg["train"]
    lr, min_lr, warmup = float(t["lr"]), float(t["min_lr"]), int(t["warmup"])
    if step < warmup:
        return lr * (step + 1) / warmup
    span = total_steps - warmup
    p = 1.0 if span <= 0 else min(1.0, (step - warmup) / span)
    return min_lr + (lr - min_lr) * 0.5 * (1.0 + math.cos(math.pi * p))


def make_scheduler(opt: torch.optim.Optimizer, cfg: dict[str, Any], total_steps: int) -> LambdaLR:
    """Harmonogram `lr_at` jako `LambdaLR` (mnożnik względem `lr`) — ma `state_dict` do wznawiania."""
    base = float(cfg["train"]["lr"])
    return LambdaLR(opt, lambda s: lr_at(s, cfg, total_steps) / base)


@torch.no_grad()
def evaluate(
    model: nn.Module, x: torch.Tensor, y: torch.Tensor, micro_batch: int, device: str
) -> float:
    """Średnia strata na zbiorze `(x, y)`, liczona w mikropartiach (ważona liczbą okien)."""
    was_training = model.training
    model.eval()
    total = 0.0
    for i in range(0, len(x), micro_batch):
        xb, yb = x[i : i + micro_batch].to(device), y[i : i + micro_batch].to(device)
        _, loss, _ = model(xb, yb)
        total += loss.item() * len(xb)
    model.train(was_training)
    return total / len(x)


# --- checkpoint ------------------------------------------------------------------


def _without_paths(cfg: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in cfg.items() if k != "paths"}


def _save_checkpoint(path: Path, state: dict[str, Any]) -> Path:
    """Zapis atomowy: plik tymczasowy, potem zamiana — przerwanie nie zostawi uszkodzonego pliku."""
    tmp = path.with_name(path.name + ".tmp")
    torch.save(state, tmp)
    os.replace(tmp, path)
    return path


def _check_resume(ck: dict[str, Any], cfg: dict[str, Any], seed: int, steps: int) -> None:
    """Wznowienie tylko z checkpointu tego samego przebiegu — inaczej zmiana w połowie treningu."""
    if _without_paths(ck["config"]) != _without_paths(cfg):
        raise ValueError("config checkpointu różni się od bieżącego (poza 'paths') — nie wznawiam")
    if ck["seed"] != seed:
        raise ValueError(f"checkpoint ma seed {ck['seed']}, a podano {seed}")
    if ck["total_steps"] != steps:
        raise ValueError(f"checkpoint jest z przebiegu na {ck['total_steps']} kroków, a podano {steps}")


def _prepare_log(path: Path, start: int) -> None:
    """Nowy log z nagłówkiem albo — przy wznowieniu z kroku `start` — usunięcie wierszy `step > start`."""
    if start == 0 or not path.exists():
        with open(path, "w", newline="") as f:
            csv.writer(f).writerow(LOG_COLUMNS)
        return
    with open(path, newline="") as f:
        rows = [r for r in csv.reader(f)][1:]
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(LOG_COLUMNS)
        w.writerows(r for r in rows if int(r[0]) <= start)


# --- pętla ---------------------------------------------------------------------------


def train(
    cfg: dict[str, Any],
    genome: dict[str, np.ndarray],
    out_dir: str | Path,
    seed: int,
    steps: int,
    device: str,
    resume: str | Path | None = None,
    log: Callable[[str], None] = print,
) -> Path:
    """Trenuje model przez `steps` kroków (0 = model losowy) i zwraca ścieżkę ostatniego checkpointu.

    Zapisuje do `out_dir`: `step_<n>.pt` co `ckpt_every` kroków i po ostatnim, oraz `log.csv`.
    """
    t = cfg["train"]
    batch, micro = int(t["batch_size"]), int(t["micro_batch"])
    if batch % micro:
        raise ValueError(f"batch_size ({batch}) musi być podzielne przez micro_batch ({micro})")
    accum = batch // micro
    window = int(cfg["data"]["window"])
    eval_every, ckpt_every = int(t["eval_every"]), int(t["ckpt_every"])
    vocab = int(cfg["model"]["vocab_size"])
    start_loss = math.log(vocab)  # losowe zgadywanie z 5 liter

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    model = build_model(cfg, seed).to(device)
    sampler = LMSampler.from_config(cfg, genome, seed)
    x_val, y_val = val_set_from_config(cfg, genome)
    opt = make_optimizer(model, cfg)
    sched = make_scheduler(opt, cfg, steps)

    start = 0
    if resume is not None:
        ck = torch.load(resume, map_location="cpu", weights_only=False)
        _check_resume(ck, cfg, seed, steps)
        model.load_state_dict(ck["model"])
        opt.load_state_dict(ck["optimizer"])
        sched.load_state_dict(ck["scheduler"])
        sampler.load_state_dict(ck["sampler"])
        random.setstate(ck["rng"]["python"])
        np.random.set_state(ck["rng"]["numpy"])
        torch.set_rng_state(ck["rng"]["torch"])
        start = int(ck["step"])
        log(f"wznowienie z {resume} (krok {start})")

    def checkpoint(step: int) -> Path:
        return _save_checkpoint(out_dir / f"step_{step}.pt", {
            "model": model.state_dict(),
            "optimizer": opt.state_dict(),
            "scheduler": sched.state_dict(),
            "step": step,
            "config": copy.deepcopy(cfg),
            "git_commit": git_commit(),
            "rng": {
                "python": random.getstate(),
                "numpy": np.random.get_state(),
                "torch": torch.get_rng_state(),
            },
            "sampler": sampler.state_dict(),
            "seed": seed,
            "total_steps": steps,
        })

    log_path = out_dir / "log.csv"
    _prepare_log(log_path, start)
    last = checkpoint(start) if start >= steps else None  # 0 kroków = sama inicjalizacja

    model.train()
    with open(log_path, "a", newline="") as f:
        writer = csv.writer(f)
        for step in range(start + 1, steps + 1):
            t0 = time.perf_counter()
            lr = sched.get_last_lr()[0]
            train_loss = torch.zeros((), device=device)
            for _ in range(accum):
                x, y = sampler.batch(micro)
                _, loss, _ = model(x.to(device), y.to(device))
                # Dzielimy przez liczbę mikropartii: suma gradientów = gradient średniej po 64 oknach.
                (loss / accum).backward()
                train_loss += loss.detach() / accum
            torch.nn.utils.clip_grad_norm_(model.parameters(), float(t["grad_clip"]))  # pełny gradient
            opt.step()
            sched.step()
            opt.zero_grad(set_to_none=True)
            train_loss_v = train_loss.item()
            sec = time.perf_counter() - t0  # bez ewaluacji — to jest czas samego kroku

            val = None
            if step == 1 or step % eval_every == 0 or step == steps:
                val = evaluate(model, x_val, y_val, micro, device)
                log(f"krok {step}/{steps}  train {train_loss_v:.4f}  val {val:.4f}  "
                    f"lr {lr:.2e}  {sec:.2f} s/krok")
                if step == 1 and start == 0 and abs(val - start_loss) > START_TOL:
                    log(f"UWAGA: strata na starcie {val:.3f}, oczekiwano ≈ ln {vocab} = {start_loss:.3f} "
                        f"(§9.5) — sprawdź inicjalizację i dane")
            writer.writerow([
                step, f"{train_loss_v:.6f}", "" if val is None else f"{val:.6f}",
                f"{lr:.6e}", step * batch * window, f"{sec:.4f}",
            ])
            f.flush()
            if step % ckpt_every == 0 or step == steps:
                last = checkpoint(step)
    assert last is not None
    return last


def summarize_log(path: str | Path, full_steps: int) -> dict[str, float]:
    """Podsumowanie `log.csv` do kontroli §9.5 i szacunku czasu pełnego treningu.

    Zwraca: `steps`, `first_val`, `final_val`, `final_train`, `median_sec` (mediana s/krok,
    bez ewaluacji) i `est_hours` = `median_sec × full_steps / 3600`.
    """
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"{path}: log bez kroków")
    vals = [float(r["val_loss"]) for r in rows if r["val_loss"] != ""]
    median_sec = float(np.median([float(r["sec_per_step"]) for r in rows]))
    return {
        "steps": int(rows[-1]["step"]),
        "first_val": vals[0],
        "final_val": vals[-1],
        "final_train": float(rows[-1]["train_loss"]),
        "median_sec": median_sec,
        "est_hours": median_sec * full_steps / 3600,
    }
