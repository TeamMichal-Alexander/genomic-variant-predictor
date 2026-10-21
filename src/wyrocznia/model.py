"""Model DNA-GPT: mały Transformer decoder-only uczony na genomie (TECHNICAL §8).

Architektura i inicjalizacja są przepisane 1:1 ze wzorca w §8; dodane są tylko budowa
z configu, licznik parametrów i czytelne błędy dla złej konfiguracji lub za długiego wejścia.

Warstwy do sondowania (§8, §10): `h_0` = osadzenie (litera + pozycja), `h_1…h_6` = strumień
rezydualny po kolejnych blokach, PRZED końcowym `ln_f`. Razem 7 warstw.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

import torch
import torch.nn as nn
import torch.nn.functional as F


@dataclass
class GPTConfig:
    """Hiperparametry modelu; domyślne wartości = §8 = sekcja `model` w `configs/default.yaml`."""

    vocab_size: int = 5
    ctx_len: int = 512
    n_layer: int = 6
    n_head: int = 8
    d_model: int = 256
    d_ff: int = 1024
    dropout: float = 0.0

    @classmethod
    def from_config(cls, cfg: dict[str, Any]) -> GPTConfig:
        """Buduje konfigurację z sekcji `model` configu.

        Nieznany klucz (np. literówka `n_layers`) kończy się `TypeError` — nie chcemy
        po cichu dostać modelu z wartościami domyślnymi.
        """
        return cls(**cfg["model"])


class Block(nn.Module):
    """Blok Transformera z pre-LayerNorm: x + Attn(LN(x)), potem x + MLP(LN(x))."""

    def __init__(self, c: GPTConfig):
        super().__init__()
        self.n_head, self.p = c.n_head, c.dropout
        self.ln1, self.ln2 = nn.LayerNorm(c.d_model), nn.LayerNorm(c.d_model)
        self.qkv = nn.Linear(c.d_model, 3 * c.d_model)
        self.proj = nn.Linear(c.d_model, c.d_model)
        self.mlp = nn.Sequential(nn.Linear(c.d_model, c.d_ff), nn.GELU(), nn.Linear(c.d_ff, c.d_model))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        B, T, C = x.shape
        q, k, v = self.qkv(self.ln1(x)).split(C, dim=2)
        q, k, v = (t.view(B, T, self.n_head, C // self.n_head).transpose(1, 2) for t in (q, k, v))
        # is_causal=True: pozycja t widzi tylko pozycje 0…t (maska trójkątna)
        y = F.scaled_dot_product_attention(q, k, v, is_causal=True, dropout_p=self.p if self.training else 0.0)
        x = x + self.proj(y.transpose(1, 2).reshape(B, T, C))
        return x + self.mlp(self.ln2(x))


class DNAGPT(nn.Module):
    """GPT na literach DNA (A=0, C=1, G=2, T=3, N=4)."""

    def __init__(self, c: GPTConfig):
        super().__init__()
        if c.d_model % c.n_head != 0:
            raise ValueError(f"d_model ({c.d_model}) musi być podzielne przez n_head ({c.n_head})")
        self.c = c
        self.tok = nn.Embedding(c.vocab_size, c.d_model)
        self.pos = nn.Embedding(c.ctx_len, c.d_model)
        self.blocks = nn.ModuleList(Block(c) for _ in range(c.n_layer))
        self.ln_f = nn.LayerNorm(c.d_model)
        self.head = nn.Linear(c.d_model, c.vocab_size, bias=False)
        self.head.weight = self.tok.weight  # wiązanie wag: osadzenie ↔ warstwa wyjściowa
        self.apply(self._init)
        for n, p in self.named_parameters():  # skalowanie gałęzi rezydualnych
            if n.endswith("proj.weight") or n.endswith("mlp.2.weight"):
                nn.init.normal_(p, 0.0, 0.02 / math.sqrt(2 * c.n_layer))

    @staticmethod
    def _init(m: nn.Module) -> None:
        if isinstance(m, (nn.Linear, nn.Embedding)):
            nn.init.normal_(m.weight, 0.0, 0.02)
        if isinstance(m, nn.Linear) and m.bias is not None:
            nn.init.zeros_(m.bias)

    def forward(
        self,
        idx: torch.Tensor,
        targets: torch.Tensor | None = None,
        return_hidden: bool = False,
    ) -> tuple[torch.Tensor, torch.Tensor | None, list[torch.Tensor] | None]:
        """Przebieg modelu.

        Args:
            idx: kody liter, kształt `(B, T)`, `T ≤ ctx_len`.
            targets: cele, kształt `(B, T)`. **Model nie przesuwa celu** — strata to
                `cross_entropy(logits[b, t], targets[b, t])`. Przesunięcie o 1 robi
                wywołujący (`data_lm`: 513 liter → wejście `[:512]`, cel `[1:513]`).
            return_hidden: czy zwrócić stany `h_0…h_6`.

        Returns:
            `(logits, loss, hidden)`: logity `(B, T, vocab_size)`; strata albo `None` bez
            `targets`; lista 7 tensorów `(B, T, d_model)` (osadzenie + wyjście każdego bloku,
            przed `ln_f`) albo `None` bez `return_hidden`.
        """
        B, T = idx.shape
        if T > self.c.ctx_len:
            raise ValueError(f"wejście ma długość {T}, a kontekst modelu to {self.c.ctx_len}")
        x = self.tok(idx) + self.pos(torch.arange(T, device=idx.device))
        hidden = [x] if return_hidden else None  # warstwa 0 = osadzenie
        for blk in self.blocks:
            x = blk(x)
            if return_hidden:
                hidden.append(x)  # warstwy 1..6 = wyjścia bloków
        logits = self.head(self.ln_f(x))
        loss = None if targets is None else F.cross_entropy(logits.reshape(-1, logits.size(-1)), targets.reshape(-1))
        return logits, loss, hidden


def count_params(model: nn.Module) -> int:
    """Liczba parametrów; wspólny tensor (osadzenie = głowa) liczony raz."""
    return sum(p.numel() for p in model.parameters())
