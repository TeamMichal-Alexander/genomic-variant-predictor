"""Dostrajanie obciętego modelu DNA na etykietach B/P (OpenSpec `e5-finetune`, plan: design.md FT1–FT7).

Sonda liniowa na zamrożonych cechach nie umie wydobyć nieliniowych kombinacji kontekstu. Tu sieć
(osadzenia + pierwsze `n_blocks` bloków) uczy się razem z małą głową. Głowa widzi to samo co sonda:
Δ = h_ALT − h_REF po ostatnim bloku, uśrednione od wariantu do końca okna (`down`). Pytanie główne
(F2): czy dostrojony `pre` jest lepszy od dostrojonego `rand` — czyli czy pretraining pomaga.

Protokół (FT3): fold testowy k, walidacja (k + 1) mod 5 tylko do wyboru epoki, uczenie na reszcie.
Hiperparametry z sekcji `finetune` configu, identyczne dla `pre` i `rand`. Czyta wyłącznie `S_main`.
"""

from __future__ import annotations

import copy
import json
import math
import time
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F

from wyrocznia import analysis as A
from wyrocznia import combined as CB
from wyrocznia import metrics as M
from wyrocznia.extract import load_model
from wyrocznia.model import DNAGPT
from wyrocznia.utils import set_seed

N_FOLDS = 5
REQUIRED = ("models", "n_blocks", "max_epochs", "pairs_per_batch", "micro_pairs", "eval_pairs", "lr_backbone",
            "lr_head", "warmup_frac", "weight_decay", "betas", "grad_clip", "seed", "budget_hours",
            "fallback_epochs", "measure_steps", "out_dir")


def finetune_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `finetune` configu; brak klucza = błąd (nie chcemy cichych wartości domyślnych)."""
    p = cfg.get("finetune")
    if not p:
        raise KeyError("brak sekcji `finetune` w configu")
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"finetune: brak kluczy {missing}")
    if int(p["pairs_per_batch"]) % int(p["micro_pairs"]):
        raise ValueError("pairs_per_batch musi być podzielne przez micro_pairs")
    return dict(p)


# --- model (FT1) ---------------------------------------------------------------------------------


class FTModel(nn.Module):
    """Osadzenia + pierwsze `n_blocks` bloków modelu bazowego + głowa na Δ `down`.

    Bloki 4–6, `ln_f` i głowa językowa są odrzucane. Wagi zachowanych części są kopiowane z modelu
    bazowego, więc przed dostrajaniem Δ = cechy `down` warstwy `n_blocks` z ekstrakcji.
    """

    def __init__(self, base: DNAGPT, n_blocks: int, var_index: int) -> None:
        super().__init__()
        if not 1 <= n_blocks <= len(base.blocks):
            raise ValueError(f"n_blocks = {n_blocks} poza zakresem 1…{len(base.blocks)}")
        base = copy.deepcopy(base)
        self.var_index = int(var_index)
        self.tok, self.pos = base.tok, base.pos
        self.blocks = nn.ModuleList(list(base.blocks)[:n_blocks])
        d = base.c.d_model
        self.norm = nn.LayerNorm(d)
        self.out = nn.Linear(d, 1)

    def hidden(self, idx: torch.Tensor) -> torch.Tensor:
        """Stan po ostatnim zachowanym bloku, (B, T, d)."""
        x = self.tok(idx) + self.pos(torch.arange(idx.shape[1], device=idx.device))
        for blk in self.blocks:
            x = blk(x)
        return x

    def delta(self, ref: torch.Tensor, alt: torch.Tensor) -> torch.Tensor:
        """Δ `down`: średnia h_ALT − h_REF po pozycjach var_index…koniec (REF i ALT w jednym przebiegu)."""
        b = ref.shape[0]
        h = self.hidden(torch.cat([ref, alt]))
        return (h[b:] - h[:b])[:, self.var_index:].mean(dim=1)

    def forward(self, ref: torch.Tensor, alt: torch.Tensor) -> torch.Tensor:
        return self.out(self.norm(self.delta(ref, alt))).squeeze(-1)


def build_ft_model(ckpt: str | Path, cfg: dict[str, Any], tag: str, n_blocks: int, var_index: int,
                   seed: int, device: str = "cpu") -> tuple[FTModel, dict[str, Any]]:
    """Model do dostrajania z checkpointu (kontrole `load_model`); głowa inicjalizowana z ziarnem `seed`."""
    base, info = load_model(ckpt, cfg, tag, device="cpu")
    set_seed(seed)
    model = FTModel(base, n_blocks, var_index)
    return model.to(device), info


# --- uczenie (FT2) ---------------------------------------------------------------------------------


def make_ft_optimizer(model: FTModel, p: dict[str, Any]) -> torch.optim.AdamW:
    """AdamW: sieć lr_backbone, głowa lr_head; weight decay tylko dla wag `nn.Linear`."""
    head_ids = {id(t) for t in list(model.norm.parameters()) + list(model.out.parameters())}
    lin_w = {id(m.weight) for m in model.modules() if isinstance(m, nn.Linear)}
    groups: dict[tuple[bool, bool], list[torch.Tensor]] = {}
    for prm in model.parameters():
        groups.setdefault((id(prm) in head_ids, id(prm) in lin_w), []).append(prm)
    wd, lr_b, lr_h = float(p["weight_decay"]), float(p["lr_backbone"]), float(p["lr_head"])
    param_groups = [{"params": ps, "lr": lr_h if head else lr_b, "weight_decay": wd if decay else 0.0}
                    for (head, decay), ps in groups.items()]
    return torch.optim.AdamW(param_groups, betas=tuple(p["betas"]))


def lr_factor(step: int, total: int, warmup_frac: float) -> float:
    """Rozgrzewka liniowa (`warmup_frac` kroków), potem liniowo do 0 w kroku `total`."""
    warm = max(1, round(warmup_frac * total))
    if step < warm:
        return (step + 1) / warm
    return max(0.0, (total - step) / max(1, total - warm))


def _pairs(windows: np.ndarray, alt: np.ndarray, idx: np.ndarray, var_index: int,
           device: str) -> tuple[torch.Tensor, torch.Tensor]:
    ref = torch.from_numpy(np.asarray(windows[idx]).astype(np.int64))
    a = ref.clone()
    a[:, var_index] = torch.from_numpy(np.asarray(alt[idx]).astype(np.int64))
    return ref.to(device), a.to(device)


@torch.no_grad()
def predict(model: FTModel, windows: np.ndarray, alt: np.ndarray, idx: np.ndarray, batch_pairs: int,
            device: str) -> np.ndarray:
    """Logity dla wariantów `idx` (bez gradientu)."""
    model.eval()
    out = []
    for s in range(0, len(idx), batch_pairs):
        ref, a = _pairs(windows, alt, idx[s:s + batch_pairs], model.var_index, device)
        out.append(model(ref, a).float().cpu().numpy())
    return np.concatenate(out) if out else np.zeros(0)


def select_epoch(val_aucs: Sequence[float]) -> int:
    """Epoka (od 1) z najwyższym AUC walidacyjnym; remis → wcześniejsza."""
    best = max(val_aucs)
    return next(i for i, v in enumerate(val_aucs, 1) if v >= best - 1e-12)


def train_fold(model: FTModel, windows: np.ndarray, alt: np.ndarray, y: np.ndarray, train_idx: np.ndarray,
               val_idx: np.ndarray, p: dict[str, Any], epochs: int, device: str, rng: np.random.Generator,
               log: Callable[[str], None] = print, max_steps: int | None = None) -> dict[str, Any]:
    """Uczy model na `train_idx`, po każdej epoce AUC na `val_idx`; zwraca wagi wybranej epoki i krzywe.

    `max_steps` (tylko pomiar czasu) przerywa uczenie po tylu krokach.
    """
    B, micro = int(p["pairs_per_batch"]), int(p["micro_pairs"])
    steps_per_epoch = math.ceil(len(train_idx) / B)
    total = epochs * steps_per_epoch
    opt = make_ft_optimizer(model, p)
    sched = torch.optim.lr_scheduler.LambdaLR(opt, lambda s: lr_factor(s, total, float(p["warmup_frac"])))
    n_pos = int(y[train_idx].sum())
    pos_weight = torch.tensor((len(train_idx) - n_pos) / max(n_pos, 1), device=device)
    curve, best_state, step = [], None, 0
    for ep in range(1, epochs + 1):
        model.train()
        order = rng.permutation(train_idx)
        losses, t0 = [], time.perf_counter()
        for s in range(0, len(order), B):
            batch = order[s:s + B]
            opt.zero_grad(set_to_none=True)
            batch_loss = 0.0
            for m in range(0, len(batch), micro):
                mb = batch[m:m + micro]
                ref, a = _pairs(windows, alt, mb, model.var_index, device)
                target = torch.from_numpy(y[mb].astype(np.float32)).to(device)
                loss = F.binary_cross_entropy_with_logits(model(ref, a), target, pos_weight=pos_weight)
                (loss * len(mb) / len(batch)).backward()
                batch_loss += float(loss.detach()) * len(mb) / len(batch)
            torch.nn.utils.clip_grad_norm_(model.parameters(), float(p["grad_clip"]))
            opt.step()
            sched.step()
            losses.append(batch_loss)
            step += 1
            if max_steps is not None and step >= max_steps:
                return {"steps": step, "seconds": time.perf_counter() - t0}
        val_auc = M.auc(y[val_idx], predict(model, windows, alt, val_idx, int(p["eval_pairs"]), device))
        curve.append({"epoch": ep, "train_loss": float(np.mean(losses)), "val_auc": float(val_auc),
                      "seconds": time.perf_counter() - t0})
        log(f"    epoka {ep}: strata {np.mean(losses):.4f}  AUC walid. {val_auc:.4f}  ({time.perf_counter() - t0:.0f} s)")
        if best_state is None or val_auc > max(c["val_auc"] for c in curve[:-1]) + 1e-12:
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
    best_epoch = select_epoch([c["val_auc"] for c in curve])
    return {"state": best_state, "curve": curve, "best_epoch": best_epoch}


# --- protokół foldów (FT3) ---------------------------------------------------------------------------


def fold_split(folds: Any, k: int, n_folds: int = N_FOLDS) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Indeksy (uczenie, walidacja, test) dla foldu testowego k; walidacja = (k + 1) mod n_folds."""
    folds = np.asarray(folds)
    v = (k + 1) % n_folds
    return np.flatnonzero((folds != k) & (folds != v)), np.flatnonzero(folds == v), np.flatnonzero(folds == k)


def run_model_cv(make_model: Callable[[], FTModel], windows: np.ndarray, alt: np.ndarray, s_main: pd.DataFrame,
                 p: dict[str, Any], epochs: int, device: str, ckpt_dir: str | Path | None = None,
                 log: Callable[[str], None] = print) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Pełny protokół foldów dla jednego modelu wyjściowego → OOF i krzywe."""
    y = s_main["label"].to_numpy().astype(np.int64)
    folds = s_main["fold"].to_numpy()
    score = np.full(len(y), np.nan)
    epoch_col = np.zeros(len(y), dtype=np.int64)
    info: dict[str, Any] = {"folds": []}
    for k in range(N_FOLDS):
        tr, va, te = fold_split(folds, k)
        model = make_model().to(device)
        rng = np.random.default_rng(int(p["seed"]) * 1000 + k)
        log(f"  fold {k}: uczenie {len(tr)}, walidacja {len(va)} (fold {(k + 1) % N_FOLDS}), test {len(te)}")
        t0 = time.perf_counter()
        res = train_fold(model, windows, alt, y, tr, va, p, epochs, device, rng, log=log)
        model.load_state_dict(res["state"])
        score[te] = predict(model, windows, alt, te, int(p["eval_pairs"]), device)
        epoch_col[te] = res["best_epoch"]
        if ckpt_dir is not None:
            Path(ckpt_dir).mkdir(parents=True, exist_ok=True)
            torch.save({"model": res["state"], "fold": k, "best_epoch": res["best_epoch"], "finetune": p},
                       Path(ckpt_dir) / f"fold_{k}.pt")
        info["folds"].append({"fold": k, "val_fold": (k + 1) % N_FOLDS, "best_epoch": res["best_epoch"],
                              "curve": res["curve"], "test_auc": float(M.auc(y[te], score[te])),
                              "seconds": time.perf_counter() - t0})
    oof = pd.DataFrame({"variation_id": s_main["variation_id"].to_numpy(), "gene": s_main["gene"].to_numpy(),
                        "label": y, "fold": folds, "score": score, "epoch": epoch_col})
    return oof, info


# --- czas i reguła awaryjna (FT4) ------------------------------------------------------------------------


def forecast_hours(sec_per_step: float, sec_per_eval_pair: float, folds: Any, epochs: int, p: dict[str, Any],
                   n_models: int) -> float:
    """Prognoza łącznego czasu: kroki uczenia + ewaluacje walidacyjne po epokach + predykcje testu."""
    folds = np.asarray(folds)
    total = 0.0
    for k in range(N_FOLDS):
        tr, va, te = fold_split(folds, k)
        steps = epochs * math.ceil(len(tr) / int(p["pairs_per_batch"]))
        total += steps * sec_per_step + (epochs * len(va) + len(te)) * sec_per_eval_pair
    return n_models * total / 3600.0


def choose_epochs(forecast: Callable[[int], float], budget_hours: float, fallback: Sequence[int]) -> int | None:
    """Pierwsza liczba epok z listy, której prognoza mieści się w budżecie; None = żadna (decyzja zespołu)."""
    for e in fallback:
        if forecast(int(e)) <= budget_hours:
            return int(e)
    return None


# --- analiza (FT5) ---------------------------------------------------------------------------------------


def _ci(bm: A.BootMatrix, n: str) -> dict[str, float]:
    lo, hi = np.nanpercentile(bm.column(n), [2.5, 97.5])
    return {"auc": float(bm.point[n]), "ci_low": float(lo), "ci_high": float(hi)}


def _strip(d: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in d.items() if k != "boot"}


def analyze(y: Any, genes: Any, folds: Any, scores: dict[str, np.ndarray], trinuc_classes: Any,
            n_boot: int, seed: int, gene_bar: float = 0.564, flag_tol: float = 0.51) -> dict[str, Any]:
    """F1–F3 i diagnostyka. `scores` musi mieć `ft_pre`, `ft_rand`; opcjonalnie `probe`, `trinuc`, `C_0`."""
    bm = A.boot_auc_matrix(y, scores, genes, n_boot=n_boot, seed=seed)
    out: dict[str, Any] = {"auc": {n: _ci(bm, n) for n in bm.names}}
    out["F2"] = {**_strip(A.pair_aggregate(bm, ["ft_pre"], ["ft_rand"])), "question": "FT(pre) − FT(rand)"}
    if bm.has("probe"):
        out["F1"] = {**_strip(A.pair_aggregate(bm, ["ft_pre"], ["probe"])), "question": "FT(pre) − sonda pre"}
    out["F3"] = {ref: {**_strip(A.pair_aggregate(bm, ["ft_pre"], [ref])), "question": f"FT(pre) − {ref}"}
                 for ref in ("trinuc", "C_0") if bm.has(ref)}
    ft = {n: scores[n] for n in ("ft_pre", "ft_rand")}
    by_gene, _ = CB.boot_within_matrix(y, ft, genes, genes, n_boot=n_boot, seed=seed)
    by_tri, full_tri = CB.boot_within_matrix(y, ft, CB.within_groups(trinuc_classes, folds), genes,
                                             n_boot=n_boot, seed=seed)
    out["within_gene"] = {n: _ci(by_gene, n) for n in ft}
    out["within_trinuc_fold"] = {n: {**_ci(by_tri, n), "n_groups_used": full_tri[n]["n_groups_used"]} for n in ft}
    out["gene_signal_flag"] = bool(out["within_gene"]["ft_pre"]["auc"] <= flag_tol
                                   and out["auc"]["ft_pre"]["auc"] > gene_bar)
    out["note"] = "1 seed: CI obejmuje tylko losowość genów, nie zmienność między treningami"
    return out


def to_jsonable(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer, np.bool_)):
        return obj.item()
    return obj


def t4_rows(info: dict[str, dict[str, Any]], analysis: dict[str, Any]) -> pd.DataFrame:
    """Tabela T4: wiersz na model wyjściowy (AUC z CI, epoki foldów, czas)."""
    rows = []
    for tag, key in (("pre", "ft_pre"), ("rand", "ft_rand")):
        a = analysis["auc"][key]
        folds = info[tag]["folds"]
        rows.append({"model": info[tag]["source"], "n_blocks": info[tag]["n_blocks"], "auc": a["auc"],
                     "ci_low": a["ci_low"], "ci_high": a["ci_high"],
                     "auc_within_gene": analysis["within_gene"][key]["auc"],
                     "auc_within_trinuc_fold": analysis["within_trinuc_fold"][key]["auc"],
                     "best_epochs": " ".join(str(f["best_epoch"]) for f in folds),
                     "minutes": sum(f["seconds"] for f in folds) / 60})
    return pd.DataFrame(rows)


def save_results(out_dir: str | Path, tables_dir: str | Path, oofs: dict[str, pd.DataFrame],
                 report: dict[str, Any], t4: pd.DataFrame) -> None:
    out_dir, tables_dir = Path(out_dir), Path(tables_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    for tag, oof in oofs.items():
        oof.to_parquet(out_dir / f"oof_ft_{tag}.parquet", index=False)
    (out_dir / "finetune.json").write_text(json.dumps(to_jsonable(report), indent=1, ensure_ascii=False))
    t4.to_csv(tables_dir / "T4_finetune.csv", index=False)
