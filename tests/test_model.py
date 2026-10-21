"""Testy modelu DNA-GPT: konfiguracja, kształty, warstwy, przyczynowość, przeuczenie (TECHNICAL §8, §17)."""

from __future__ import annotations

import time
from dataclasses import asdict

import numpy as np
import pytest
import torch
import torch.nn.functional as F

from wyrocznia.model import DNAGPT, GPTConfig, count_params
from wyrocznia.utils import get_device

# Mini-konfiguracja do szybkiego testu przeuczenia (design D7).
TINY = GPTConfig(ctx_len=64, n_layer=2, n_head=4, d_model=64, d_ff=256)


def random_acgt(shape: tuple[int, ...], seed: int = 0) -> torch.Tensor:
    """Losowe litery A/C/G/T (kody 0–3, bez N) z ustalonego ziarna."""
    rng = np.random.default_rng(seed)
    return torch.from_numpy(rng.integers(0, 4, size=shape)).long()


@pytest.fixture
def model_cfg(cfg) -> GPTConfig:
    return GPTConfig.from_config(cfg)


@pytest.fixture
def model(model_cfg) -> DNAGPT:
    """Pełny model z configu projektu, na CPU, w trybie eval."""
    torch.manual_seed(0)
    return DNAGPT(model_cfg).eval()


# --- konfiguracja -------------------------------------------------------------


def test_from_config_matches_config_section(cfg):
    assert asdict(GPTConfig.from_config(cfg)) == cfg["model"]


def test_from_config_rejects_unknown_key(cfg):
    bad = {**cfg, "model": {**cfg["model"], "n_layers": 6}}
    with pytest.raises(TypeError):
        GPTConfig.from_config(bad)


def test_d_model_not_divisible_by_heads():
    with pytest.raises(ValueError, match="n_head"):
        DNAGPT(GPTConfig(d_model=250, n_head=8))


# --- parametry i wagi -----------------------------------------------------------


def test_param_count(model):
    n = count_params(model)
    assert n == 4_871_424
    assert 4_500_000 <= n <= 5_500_000


def test_weights_tied(model):
    assert model.head.weight is model.tok.weight


# --- kontrakt forward -------------------------------------------------------------


def test_forward_shapes_without_targets(model):
    logits, loss, hidden = model(random_acgt((2, 512)))
    assert logits.shape == (2, 512, 5)
    assert loss is None
    assert hidden is None


def test_loss_is_not_shifted(model):
    """Model liczy stratę pozycja w pozycję — przesunięcie celu robi wywołujący (data_lm)."""
    idx, targets = random_acgt((2, 512), seed=1), random_acgt((2, 512), seed=2)
    with torch.no_grad():
        logits, loss, _ = model(idx, targets)
    expected = F.cross_entropy(logits.reshape(-1, 5), targets.reshape(-1))
    assert torch.allclose(loss, expected)


def test_input_longer_than_context(model):
    with pytest.raises(ValueError, match="513"):
        model(random_acgt((1, 513)))


# --- stany ukryte h_0…h_6 ---------------------------------------------------------


def test_hidden_has_seven_layers(model):
    with torch.no_grad():
        _, _, hidden = model(random_acgt((2, 512)), return_hidden=True)
    assert len(hidden) == 7
    assert all(h.shape == (2, 512, 256) for h in hidden)


def test_layer0_is_embedding(model):
    idx = random_acgt((2, 512))
    with torch.no_grad():
        _, _, hidden = model(idx, return_hidden=True)
        expected = model.tok(idx) + model.pos(torch.arange(512))
    assert torch.equal(hidden[0], expected)


def test_layer6_is_before_ln_f(model):
    with torch.no_grad():
        logits, _, hidden = model(random_acgt((2, 512)), return_hidden=True)
        assert torch.allclose(model.head(model.ln_f(hidden[6])), logits)


# --- przyczynowość --------------------------------------------------------------------


def _changed_at(idx: torch.Tensor, pos: int) -> torch.Tensor:
    """Kopia `idx` z inną literą (A↔G, C↔T) na pozycji `pos`."""
    out = idx.clone()
    out[:, pos] = (out[:, pos] + 2) % 4
    return out


def _run_pair(model: DNAGPT, a: torch.Tensor, b: torch.Tensor, device: str):
    model = model.to(device)
    with torch.no_grad():
        la, _, ha = model(a.to(device), return_hidden=True)
        lb, _, hb = model(b.to(device), return_hidden=True)
    return [la, *ha], [lb, *hb]


def test_causality_cpu(model):
    """Zmiana litery na pozycji 300 nie zmienia NICZEGO na pozycjach < 300 (dokładnie, na CPU)."""
    idx = random_acgt((2, 512))
    outs_a, outs_b = _run_pair(model, idx, _changed_at(idx, 300), "cpu")
    for a, b in zip(outs_a, outs_b):
        assert torch.equal(a[:, :300], b[:, :300])
    # kontrola pozytywna: od pozycji 300 model reaguje (inaczej test przeszedłby dla modelu „ślepego”)
    assert any(not torch.equal(a[:, 300:], b[:, 300:]) for a, b in zip(outs_a[2:], outs_b[2:]))


@pytest.mark.skipif(not torch.backends.mps.is_available(), reason="MPS niedostępne")
def test_causality_mps(model):
    """Jak wyżej, ale na MPS — kernele mogą sumować w innej kolejności, więc z tolerancją."""
    idx = random_acgt((2, 512))
    outs_a, outs_b = _run_pair(model, idx, _changed_at(idx, 300), "mps")
    for a, b in zip(outs_a, outs_b):
        assert torch.allclose(a[:, :300], b[:, :300], atol=1e-5, rtol=0)
    assert any(not torch.allclose(a[:, 300:], b[:, 300:], atol=1e-5) for a, b in zip(outs_a[2:], outs_b[2:]))


def test_layer0_reacts_only_at_variant(model):
    """Δ_0 = h_0(ALT) − h_0(REF) jest niezerowe tylko na pozycji wariantu (256).

    Wniosek: Δ_0 zależy wyłącznie od pary (REF, ALT) — 12 możliwych wartości — więc na
    warstwie 0 sondy modelu wytrenowanego i losowego powinny dać praktycznie to samo AUC.
    """
    ref = random_acgt((4, 512))
    alt = _changed_at(ref, 256)
    with torch.no_grad():
        _, _, h_ref = model(ref, return_hidden=True)
        _, _, h_alt = model(alt, return_hidden=True)
    delta = (h_alt[0] - h_ref[0]).abs().sum(dim=-1)  # (B, T)
    assert torch.all(delta[:, 256] > 0)
    delta[:, 256] = 0
    assert torch.all(delta == 0)


# --- przeuczenie jednej partii -----------------------------------------------------------

# Kalibracja (2026-10-21, CPU, M1, z cosinusem): mini-model po 100/200/300 krokach → strata
# 0,057 / 0,014 / 0,0036, ok. 0,5 s. Próg 0,05 (zapas ×3,5 przy 200 krokach): test ma łapać
# model, który się nie uczy (strata ~ln 4), a nie migotać między maszynami.
TINY_STEPS, TINY_LR, TINY_MAX_LOSS = 200, 3e-3, 0.05
# Kalibracja pełnego modelu (2026-10-20, MPS, M1 8 GB): strata stoi na plateau ln 4 ≈ 1,386
# przez ~250 kroków (losowe ACGT — bez zapamiętania lepiej się nie da), potem spada:
# krok 300 → 1,12, 420 → 0,55, 599 → 0,264; czas 6–12 min. Bez cosinusa strata pod koniec
# skakała (0,30 → 0,66). Moment zejścia z plateau „pływa” (MPS nie jest bitowo powtarzalny):
# dwa przebiegi z tym samym ziarnem dały 0,264 i 0,468. Próg 1,0 — wyraźnie poniżej ln 4,
# z zapasem względem gorszego przebiegu: dowodzi, że cała architektura się uczy. „Blisko 0 w ~200 krokach” z §17 nie jest osiągalne dla 8 192
# losowych liter w rozsądnym czasie (dziennik 2026-10-21).
FULL_BATCH, FULL_STEPS, FULL_LR, FULL_MAX_LOSS = 16, 600, 1e-3, 1.0


def _overfit(c: GPTConfig, batch: int, steps: int, lr: float, device: str) -> tuple[float, float]:
    """Uczy model na jednej stałej partii; zwraca (strata początkowa, strata końcowa)."""
    torch.manual_seed(0)
    model = DNAGPT(c).to(device).train()
    seq = random_acgt((batch, c.ctx_len + 1), seed=3).to(device)
    x, y = seq[:, :-1], seq[:, 1:]  # przesunięcie celu jak w data_lm
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=0.0)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=steps)  # jak w treningu (§9.2)
    first = None
    for _ in range(steps):
        _, loss, _ = model(x, y)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
        sched.step()
        first = loss.item() if first is None else first
    with torch.no_grad():
        _, loss, _ = model(x, y)
    return first, loss.item()


def test_overfit_one_batch_tiny():
    """Mini-model zapamiętuje 4 losowe sekwencje × 64 litery (CPU, kilka sekund)."""
    first, last = _overfit(TINY, batch=4, steps=TINY_STEPS, lr=TINY_LR, device="cpu")
    assert first == pytest.approx(np.log(5), abs=0.1)  # start ≈ ln 5 (§9.5)
    assert last < TINY_MAX_LOSS


@pytest.mark.slow
def test_overfit_one_batch_full(model_cfg):
    """Pełna architektura z §8 zapamiętuje partię 16 × 512 (get_device()).

    Partia 16, a nie 64 jak w treningu: 64 × 512 nie mieści się w 8 GB RAM MacBooka M1
    (decyzja zespołu 2026-10-20). Architektura jest ta sama, więc test sprawdza to samo.
    Kryterium: zejście z plateau ln 4 poniżej 1,0 (kalibracja przy stałych FULL_*).
    """
    t0 = time.perf_counter()
    first, last = _overfit(model_cfg, batch=FULL_BATCH, steps=FULL_STEPS, lr=FULL_LR, device=get_device())
    print(f"\nfull overfit: {get_device()} start={first:.3f} koniec={last:.4f} czas={time.perf_counter() - t0:.0f}s")
    assert first == pytest.approx(np.log(5), abs=0.1)
    assert last < FULL_MAX_LOSS
