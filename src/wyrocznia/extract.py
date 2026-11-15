"""Ekstrakcja reakcji modelu na mutację i zero-shot LLR (TECHNICAL §10, §11.3).

Dla każdego wariantu przepuszczamy przez model dwa okna: REF (genom referencyjny) i ALT (ta sama
sekwencja z podmienioną literą na pozycji wariantu). Różnica stanów ukrytych Δ = H(ALT) − H(REF)
w każdej warstwie to „reakcja modelu na mutację” — z niej sonda (`probe.py`) próbuje odczytać,
czy wariant jest chorobotwórczy.

Model jest przyczynowy (widzi tylko lewy kontekst), więc na pozycjach przed wariantem Δ musi być
zerowe. Sprawdzamy to na prawdziwych danych w każdej partii — to dowód, że maska uwagi działa
i okna są ułożone poprawnie.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import torch
import torch.nn.functional as F

from wyrocznia.model import DNAGPT, GPTConfig
from wyrocznia.utils import sha256_file, write_meta

#: Największe dopuszczalne |Δ| przed wariantem (float32, „z dokładnością numeryczną”, §10).
CAUSAL_TOL = 1e-4
#: Zakres float16 — cechy zapisujemy w float16 (§10), więc większe wartości to błąd, nie `inf`.
FLOAT16_MAX = 65504.0


@dataclass
class ExtractResult:
    """Wynik ekstrakcji dla N par, w kolejności wejścia (float32)."""

    down: np.ndarray       # (N, L, d): średnia Δ z pozycji var…koniec okna
    site: np.ndarray       # (N, L, d): Δ na pozycji wariantu
    llr: np.ndarray        # (N, 2): [LLR_site, LLR_seq], surowe (bez zmiany znaku)
    causal_max: float      # max |Δ| przed wariantem


# --- model z checkpointu (D5) -----------------------------------------------------------------


def load_model(
    path: str | Path,
    cfg: dict[str, Any],
    tag: str,
    device: str = "cpu",
    total_steps_override: int | None = None,
) -> tuple[DNAGPT, dict[str, Any]]:
    """Model z checkpointu + informacje do `meta.json`.

    Config modelu z checkpointu musi być równy sekcji `model` bieżącego configu — inaczej cechy
    różnych modeli nie byłyby porównywalne. `rand_*` musi być krokiem 0, pozostałe (`pre_*`)
    ostatnim krokiem treningu (`total_steps`).
    """
    path = Path(path)
    ck = torch.load(path, map_location="cpu", weights_only=False)
    if ck["config"]["model"] != cfg["model"]:
        raise ValueError(f"{path}: config modelu w checkpoincie różni się od bieżącego configu")
    step, total = int(ck["step"]), int(total_steps_override or ck["total_steps"])
    if tag.startswith("rand"):
        if step != 0:
            raise ValueError(f"{path}: model losowy powinien mieć krok 0, ma {step}")
    elif step != total:
        raise ValueError(f"{path}: niepełny trening — krok {step} z {total}")
    model = DNAGPT(GPTConfig.from_config(ck["config"]))
    model.load_state_dict(ck["model"])
    model = model.to(device).eval()
    info = {
        "path": str(path), "sha256": sha256_file(path), "step": step, "total_steps": total,
        "seed": ck.get("seed"), "train_git_commit": ck.get("git_commit"),
    }
    return model, info


def latest_checkpoint(ckpt_dir: str | Path) -> Path:
    """Checkpoint z najwyższym krokiem w `checkpoints/<tag>/`."""
    files = sorted(Path(ckpt_dir).glob("step_*.pt"), key=lambda p: int(p.stem.split("_")[1]))
    if not files:
        raise FileNotFoundError(f"brak checkpointów w {ckpt_dir}")
    return files[-1]


# --- ekstrakcja (D1–D4) ------------------------------------------------------------------------


@torch.no_grad()
def extract_pairs(
    model: DNAGPT,
    windows: np.ndarray,
    alt: np.ndarray,
    var_index: int,
    batch_pairs: int,
    progress: Any | None = None,
) -> ExtractResult:
    """Δ z warstw 0…L−1 (pooling `down`/`site`), LLR i kontrola przyczynowości.

    REF i ALT idą przez model w **jednym** przebiegu (`cat`): te same jądra obliczeniowe liczą
    pozycje przed wariantem identycznie, więc Δ tam wychodzi dokładnie 0.
    """
    windows = np.asarray(windows)
    alt = np.asarray(alt)
    if windows.ndim != 2 or alt.shape != (len(windows),):
        raise ValueError(f"oczekiwano okien (N, T) i ALT (N,), jest {windows.shape} i {alt.shape}")
    if (windows[:, var_index] == alt).any():
        raise ValueError(f"ALT równe REF w wierszu {int(np.flatnonzero(windows[:, var_index] == alt)[0])}")

    device = next(model.parameters()).device
    n = len(windows)
    downs, sites, llrs = [], [], []
    causal_max = 0.0
    for start in range(0, n, batch_pairs):
        ref = torch.from_numpy(windows[start : start + batch_pairs].astype(np.int64))
        b = len(ref)
        alt_w = ref.clone()
        alt_w[:, var_index] = torch.from_numpy(alt[start : start + b].astype(np.int64))
        x = torch.cat([ref, alt_w]).to(device)
        logits, _, hidden = model(x, return_hidden=True)

        delta = torch.stack([h[b:] - h[:b] for h in hidden], dim=1)  # (b, L, T, d)
        batch_causal = float(delta[:, :, :var_index].abs().max()) if var_index > 0 else 0.0
        if batch_causal > CAUSAL_TOL:
            raise RuntimeError(
                f"złamana przyczynowość: |Δ| przed wariantem = {batch_causal:.3g} > {CAUSAL_TOL} "
                f"(partia od wiersza {start}) — sprawdź maskę uwagi i okna"
            )
        causal_max = max(causal_max, batch_causal)
        downs.append(delta[:, :, var_index:].mean(dim=2).float().cpu().numpy())
        sites.append(delta[:, :, var_index].float().cpu().numpy())

        # Zero-shot LLR (§11.3). Logity pozycji t przewidują literę t+1.
        lp = F.log_softmax(logits.float(), dim=-1)
        lp_ref, lp_alt = lp[:b], lp[b:]
        ref_d, alt_d = ref.to(device), alt_w.to(device)
        rows = torch.arange(b, device=device)
        llr_site = lp_ref[rows, var_index - 1, alt_d[:, var_index]] - lp_ref[rows, var_index - 1, ref_d[:, var_index]]
        seq_ref = lp_ref[:, :-1].gather(-1, ref_d[:, 1:, None]).squeeze(-1).sum(1)
        seq_alt = lp_alt[:, :-1].gather(-1, alt_d[:, 1:, None]).squeeze(-1).sum(1)
        llrs.append(torch.stack([llr_site, seq_alt - seq_ref], dim=1).cpu().numpy())
        if progress is not None:
            progress(start + b, n)

    return ExtractResult(
        down=np.concatenate(downs), site=np.concatenate(sites),
        llr=np.concatenate(llrs).astype(np.float32), causal_max=causal_max,
    )


# --- zapis (D2, D7) ------------------------------------------------------------------------------


def save_extraction(out_dir: str | Path, set_name: str, res: ExtractResult, ids: Any) -> list[Path]:
    """`<zbiór>_{down,site}.npy` (float16), `<zbiór>_llr.npy`, `<zbiór>_ids.npy`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    ids = np.asarray(ids)
    if len(ids) != len(res.down):
        raise ValueError(f"{len(ids)} identyfikatorów, a {len(res.down)} wierszy cech")
    paths = []
    for pool, arr in (("down", res.down), ("site", res.site)):
        if not np.isfinite(arr).all() or np.abs(arr).max() >= FLOAT16_MAX:
            raise ValueError(f"{set_name}_{pool}: wartości poza zakresem float16 albo nieskończone")
        p = out / f"{set_name}_{pool}.npy"
        np.save(p, arr.astype(np.float16))
        paths.append(p)
    for suffix, arr in (("llr", res.llr.astype(np.float32)), ("ids", ids)):
        p = out / f"{set_name}_{suffix}.npy"
        np.save(p, arr)
        paths.append(p)
    return paths


def write_extraction_meta(out_dir: str | Path, cfg: dict[str, Any], ckpt_info: dict[str, Any],
                          sets_info: dict[str, Any]) -> Path:
    """`meta.json`: config, git commit, checkpoint (ścieżka, SHA-256, krok), max |Δ| przed wariantem."""
    return write_meta(out_dir, cfg, extra={"script": "05_extract.py", "checkpoint": ckpt_info, "sets": sets_info})
