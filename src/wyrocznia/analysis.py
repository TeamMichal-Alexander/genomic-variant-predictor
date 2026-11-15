"""Analiza H1, H2 i zero-shot LLR na S_main — implementacja planu analizy (dziennik, D2–D6).

Wszystko liczymy z jednej **macierzy AUC z bootstrapu** (`BootMatrix`): wiersz = powtórzenie
(wylosowany zestaw genów), kolumna = metoda (sonda modelu × warstwa × pooling, baseline, LLR).
Każdy test to proste działanie na kolumnach tej macierzy, więc każde Δ w raporcie jest różnicą AUC
z dokładnie tych samych prób genów — tabele są ze sobą spójne.

Hipotezy (TECHNICAL §1):
- H1: model po pretrainingu > ten sam model z wagami losowymi (`pre_s<k>` vs `rand_s<k>`);
- H2: informacja o patogenności nie jest równa we wszystkich warstwach.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

import numpy as np

from wyrocznia import metrics as M

#: Remis w regule wyboru warstwy (plan D3): warstwy w odległości ≤ TOL od maksimum są „równie dobre”.
LAYER_TOL = 0.005
#: Kontrola ujemna (plan D3/D4): L0 niesie tę samą informację w `pre` i `rand`.
L0_TOL = 0.01
#: Margines praktycznej istotności (plan D5).
MARGIN = 0.02
ALL_LABELS = {
    "praktycznie istotne", "istotne, ale małe", "≈", "nierozstrzygnięte",
    "praktycznie istotne (ujemne)", "istotne, ale małe (ujemne)",
}
N_LAYERS = 7


def column_name(model: str, pool: str, layer: int) -> str:
    """Nazwa kolumny sondy, np. `pre_s0|down|L4`."""
    return f"{model}|{pool}|L{layer}"


def llr_column(model: str, kind: str) -> str:
    """Nazwa kolumny zero-shot LLR, np. `llr_site|pre_s0` (wynik = −LLR)."""
    return f"llr_{kind}|{model}"


# --- macierz AUC z bootstrapu ------------------------------------------------------------------


@dataclass
class BootMatrix:
    """AUC wszystkich metod we wszystkich powtórzeniach bootstrapu po genach."""

    names: list[str]
    boot: np.ndarray                      # (n_boot, n_metod); NaN = powtórzenie jednoklasowe
    point: dict[str, float]               # AUC na pełnych danych
    n_boot: int
    seed: int
    _index: dict[str, int] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self._index = {n: i for i, n in enumerate(self.names)}

    def column(self, name: str) -> np.ndarray:
        return self.boot[:, self._index[name]]

    def has(self, name: str) -> bool:
        return name in self._index


def boot_auc_matrix(y: Any, scores: dict[str, Any], genes: Any, n_boot: int = M.N_BOOT,
                    seed: int = M.BOOT_SEED) -> BootMatrix:
    """Macierz AUC: te same próby genów (`GeneBootstrap` z tym samym ziarnem) dla wszystkich metod.

    Indeksy wariantów każdego powtórzenia liczymy raz i używamy dla wszystkich kolumn — to szybsze
    i gwarantuje, że porównania są sparowane.
    """
    names = list(scores)
    checked = {n: M._check(y, scores[n], genes) for n in names}
    y_arr, _, genes_arr = checked[names[0]]
    ranks = {n: M._dense_ranks(checked[n][1]) for n in names}
    gb = M.GeneBootstrap(genes_arr, n_boot, seed)
    boot = np.empty((n_boot, len(names)))
    for b in range(n_boot):
        idx = gb.indices(b)
        for j, n in enumerate(names):
            dense, k = ranks[n]
            boot[b, j] = M._auc_sample(dense, k, y_arr, idx)
    point = {n: M.auc(y_arr, checked[n][1]) for n in names}
    return BootMatrix(names=names, boot=boot, point=point, n_boot=n_boot, seed=seed)


# --- narzędzia -------------------------------------------------------------------------------------


def _diff_stats(d: np.ndarray) -> dict[str, float]:
    """Δ (średnia ważnych powtórzeń), percentylowy CI 95% i p z §14.3."""
    v = d[~np.isnan(d)]
    lo, hi = np.percentile(v, [2.5, 97.5])
    p = min(1.0, 2 * min(float(np.mean(v <= 0)), float(np.mean(v >= 0))))
    return {"delta": float(v.mean()), "ci_low": float(lo), "ci_high": float(hi), "p": p,
            "p_floor": 1.0 / len(v), "n_valid": int(len(v))}


def holm(pvals: Sequence[float]) -> list[float]:
    """Korekta Holma–Bonferroniego (kolejność wyniku = kolejność wejścia)."""
    p = np.asarray(pvals, dtype=float)
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, p[i] * (len(p) - rank)))
        adj[i] = running
    return adj.tolist()


def select_layer(mean_auc: Sequence[float], tol: float = LAYER_TOL, allowed: Iterable[int] | None = None) -> int:
    """Reguła warstwy (plan D3): najwcześniejsza warstwa z AUC ≥ maksimum − tol (spośród `allowed`).

    Remisy rozstrzygamy na korzyść wcześniejszej (prostszej) warstwy, żeby nie gonić szumu.
    """
    layers = list(range(len(mean_auc))) if allowed is None else sorted(allowed)
    best = max(mean_auc[l] for l in layers)
    return next(l for l in layers if mean_auc[l] >= best - tol - 1e-12)


def mode_C(values: Iterable[float]) -> float:
    """Najczęstsze C (z foldów i seedów); remis → mniejsze C (silniejsza regularyzacja)."""
    counts = Counter(float(v) for v in values)
    top = max(counts.values())
    return min(c for c, n in counts.items() if n == top)


def _mean_point(bm: BootMatrix, models: Sequence[str], pool: str, layer: int) -> float:
    return float(np.mean([bm.point[column_name(m, pool, layer)] for m in models]))


def _mean_boot(bm: BootMatrix, models: Sequence[str], pool: str, layer: int) -> np.ndarray:
    return np.mean([bm.column(column_name(m, pool, layer)) for m in models], axis=0)


# --- H1: agregacja seedów (plan D2) --------------------------------------------------------------------


def pair_aggregate(bm: BootMatrix, cols_a: Sequence[str], cols_b: Sequence[str]) -> dict[str, Any]:
    """Δ = średnia_k [AUC(A_k) − AUC(B_k)] + wszystko, co plan D2 każe raportować obok.

    Bootstrap po genach widzi tylko losowość wyboru genów, nie różnice między treningami seedów.
    Dlatego porównujemy rozrzut seedów (SD Δ_k) z SE bootstrapu; gdy SD > SE — flaga i CI rozszerzony.
    """
    Dk = np.column_stack([bm.column(a) - bm.column(b) for a, b in zip(cols_a, cols_b)])
    D = Dk.mean(axis=1)
    valid = ~np.isnan(D)
    out: dict[str, Any] = _diff_stats(D)
    per_k = [_diff_stats(Dk[:, k]) for k in range(Dk.shape[1])]
    delta_k = [s["delta"] for s in per_k]
    se_boot = float(D[valid].std(ddof=1))
    sd_seed = float(np.std(delta_k, ddof=1)) if len(delta_k) > 1 else 0.0
    wide = 1.96 * np.sqrt(se_boot**2 + sd_seed**2 / max(len(delta_k), 1))
    seeds_agree = all(np.sign(d) == np.sign(out["delta"]) for d in delta_k) if out["delta"] != 0 else True
    out.update({
        "delta_k": delta_k, "ci_k": [[s["ci_low"], s["ci_high"]] for s in per_k],
        "seed_summary": M.seed_summary(delta_k), "all_positive": all(d > 0 for d in delta_k),
        "seeds_agree": seeds_agree, "se_boot": se_boot, "sd_seed": sd_seed,
        "seed_flag": bool(sd_seed > se_boot),
        "ci_wide_low": out["delta"] - wide, "ci_wide_high": out["delta"] + wide,
        "label": M.classify_effect(out["delta"], out["ci_low"], out["ci_high"], seeds_agree, MARGIN),
        "boot": D,
    })
    return out


def h1_analysis(bm: BootMatrix, pre: Sequence[str], rand: Sequence[str], pool: str = "down",
                tol: float = LAYER_TOL) -> dict[str, Any]:
    """H1 wg planu D3: krzywa Δ_l (warstwy 1–6) z jednoczesnym CI, kontrola L0, podsumowania (i), (ii)."""
    mean_pre = [_mean_point(bm, pre, pool, l) for l in range(N_LAYERS)]
    mean_rand = [_mean_point(bm, rand, pool, l) for l in range(N_LAYERS)]
    selected = select_layer(mean_pre, tol)
    selected_rand = select_layer(mean_rand, tol)

    rows = []
    for l in range(1, N_LAYERS):
        r = pair_aggregate(bm, [column_name(m, pool, l) for m in pre], [column_name(m, pool, l) for m in rand])
        rows.append({"layer": l, **r})
    D = np.column_stack([row["boot"] for row in rows])
    sim = M.simultaneous_ci(D, np.array([row["delta"] for row in rows]))
    for i, row in enumerate(rows):
        row.update({
            "sim_ci_low": float(sim["ci_low"][i]), "sim_ci_high": float(sim["ci_high"][i]),
            "p_adj": float(sim["p_adj"][i]),
            "label": M.classify_effect(row["delta"], float(sim["ci_low"][i]), float(sim["ci_high"][i]),
                                       row["seeds_agree"], MARGIN),
        })
        del row["boot"]

    l0 = pair_aggregate(bm, [column_name(m, pool, 0) for m in pre], [column_name(m, pool, 0) for m in rand])
    del l0["boot"]
    summary_i = pair_aggregate(bm, [column_name(m, pool, selected) for m in pre],
                               [column_name(m, pool, selected) for m in rand])
    del summary_i["boot"]

    # (ii) „najlepsze vs najlepsze”: maksimum po warstwach w KAŻDYM powtórzeniu — wybór warstwy
    # jest częścią niepewności, więc żadna strona nie zyskuje na szczęśliwym wyborze.
    best_pre = np.max([_mean_boot(bm, pre, pool, l) for l in range(N_LAYERS)], axis=0)
    best_rand = np.max([_mean_boot(bm, rand, pool, l) for l in range(N_LAYERS)], axis=0)
    summary_ii = _diff_stats(best_pre - best_rand)
    summary_ii.update({
        "point": max(mean_pre) - max(mean_rand),
        "label": M.classify_effect(summary_ii["delta"], summary_ii["ci_low"], summary_ii["ci_high"], True, MARGIN),
    })

    return {
        "pool": pool, "mean_auc_pre": mean_pre, "mean_auc_rand": mean_rand,
        "selected_layer": selected, "selected_layer_rand": selected_rand,
        "curve": rows, "sim_crit": sim["crit"],
        "pretraining_helps": bool(any(row["sim_ci_low"] > 0 for row in rows)),
        "l0_control": {**l0, "flag": bool(abs(l0["delta"]) >= L0_TOL)},
        "summary_i": {"layer": selected, "note": "lekko optymistyczne (wybór warstwy na tych samych danych, §14.4)",
                      **summary_i},
        "summary_ii": summary_ii,
    }


# --- H2 (plan D4) -------------------------------------------------------------------------------------------


def h2_analysis(bm: BootMatrix, pre: Sequence[str], rand: Sequence[str], pool: str = "down",
                trinuc: str = "baseline_trinuc", tol: float = LAYER_TOL) -> dict[str, Any]:
    """Najlepsza warstwa 1–6 vs L0 dla każdego seeda `pre` (główne) i vs trinuc (wtórne), Holm.

    L0 = s(ALT) − s(REF) (12 wektorów, rząd 3) — „okrojony typ zamiany”; porównanie z L0 mówi, czy
    kontekst dodaje coś ponad to. Porównanie z trinuc: czy model widzi więcej niż sąsiednie litery.
    """
    mean_pre = [_mean_point(bm, pre, pool, l) for l in range(N_LAYERS)]
    layer = select_layer(mean_pre, tol, allowed=range(1, N_LAYERS))
    per_seed = []
    for m in pre:
        s = _diff_stats(bm.column(column_name(m, pool, layer)) - bm.column(column_name(m, pool, 0)))
        s["label"] = M.classify_effect(s["delta"], s["ci_low"], s["ci_high"], True, MARGIN)
        per_seed.append({"model": m, **s})
    p_main = max(s["p"] for s in per_seed)  # test „wszystkie trzy” = przecięcie → największe p

    secondary = _diff_stats(_mean_boot(bm, pre, pool, layer) - bm.column(trinuc))
    secondary["label"] = M.classify_effect(secondary["delta"], secondary["ci_low"], secondary["ci_high"], True, MARGIN)
    l0_diff = _mean_point(bm, pre, pool, 0) - _mean_point(bm, rand, pool, 0)
    return {
        "pool": pool, "layer": layer, "per_seed": per_seed,
        "all_ci_positive": all(s["ci_low"] > 0 for s in per_seed),
        "p_main": p_main, "secondary_vs_trinuc": secondary,
        "p_holm": holm([p_main, secondary["p"]]),
        "l0_check": {"pre_minus_rand": l0_diff, "flag": bool(abs(l0_diff) >= L0_TOL)},
    }


# --- zero-shot LLR (plan D6) ----------------------------------------------------------------------------------


def llr_analysis(bm: BootMatrix, pre: Sequence[str], rand: Sequence[str]) -> dict[str, Any]:
    """AUC wyniku −LLR_site i −LLR_seq dla każdego modelu + średnia ± SD seedów (bez wyboru site/seq)."""
    out: dict[str, Any] = {}
    groups: dict[str, dict[str, list[float]]] = {"pre": {}, "rand": {}}
    for group, models in (("pre", pre), ("rand", rand)):
        for m in models:
            for kind in ("site", "seq"):
                name = llr_column(m, kind)
                if not bm.has(name):
                    continue
                col = bm.column(name)
                col = col[~np.isnan(col)]
                lo, hi = np.percentile(col, [2.5, 97.5])
                out.setdefault(m, {})[kind] = {"auc": bm.point[name], "ci_low": float(lo), "ci_high": float(hi)}
                groups[group].setdefault(kind, []).append(bm.point[name])
    out["summary"] = {g: {k: M.seed_summary(v) for k, v in kinds.items()} for g, kinds in groups.items()}
    return out


# --- krzywe do wykresu F1 -----------------------------------------------------------------------------------


def layer_curves(bm: BootMatrix, pre: Sequence[str], rand: Sequence[str], pool: str) -> dict[str, Any]:
    """Dla `pre` i `rand`: średnie AUC 3 seedów po warstwach, CI 95% średniej (z bootstrapu) i seedy osobno."""
    out = {}
    for group, models in (("pre", pre), ("rand", rand)):
        mean = [_mean_point(bm, models, pool, l) for l in range(N_LAYERS)]
        ci = []
        for l in range(N_LAYERS):
            col = _mean_boot(bm, models, pool, l)
            col = col[~np.isnan(col)]
            ci.append([float(v) for v in np.percentile(col, [2.5, 97.5])])
        seeds = [[bm.point[column_name(m, pool, l)] for l in range(N_LAYERS)] for m in models]
        out[group] = {"mean": mean, "ci": ci, "seeds": seeds, "models": list(models)}
    return out
