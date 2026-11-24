"""Wykresy wyników (TECHNICAL §16). PNG 300 dpi + PDF, opisy po polsku."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")  # bez okien — działa w skryptach i testach
import matplotlib.pyplot as plt  # noqa: E402

COLORS = {"pre": "#1f5fa8", "rand": "#9a9a9a"}
LABELS = {"pre": "po pretrainingu (średnia 3 seedów)", "rand": "wagi losowe (średnia 3 seedów)"}
POOL_TITLES = {"down": "pooling „down” (główny)", "site": "pooling „site” (eksploracyjny)"}
BASELINE_STYLES = ["--", "-.", ":"]


def plot_f1(curves: dict[str, dict[str, Any]], baselines: dict[str, float], n: int, n_genes: int,
            out_dir: str | Path) -> list[Path]:
    """F1 „AUC vs warstwa”: panel na pooling; pasmo = CI 95% średniej; kropki = pojedyncze seedy.

    Linie poziome: baseline'y bez modelu językowego i 0,5 (zgadywanie).
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pools = [p for p in ("down", "site") if p in curves]
    fig, axes = plt.subplots(1, len(pools), figsize=(5.5 * len(pools), 4.2), sharey=True, squeeze=False)
    for ax, pool in zip(axes[0], pools):
        for group in ("pre", "rand"):
            c = curves[pool][group]
            x = list(range(len(c["mean"])))
            lo, hi = zip(*c["ci"])
            ax.fill_between(x, lo, hi, color=COLORS[group], alpha=0.2, linewidth=0)
            ax.plot(x, c["mean"], "-o", color=COLORS[group], label=LABELS[group], markersize=4)
            for seed_vals in c["seeds"]:
                ax.plot(x, seed_vals, ".", color=COLORS[group], alpha=0.6, markersize=3)
        for (name, value), style in zip(baselines.items(), BASELINE_STYLES):
            ax.axhline(value, linestyle=style, color="#c0392b", linewidth=1, label=f"{name} ({value:.3f})".replace(".", ","))
        ax.axhline(0.5, color="black", linewidth=0.6, alpha=0.5)
        ax.set_title(POOL_TITLES.get(pool, pool), fontsize=10)
        ax.set_xlabel("warstwa (0 = osadzenie)")
        ax.set_xticks(range(len(curves[pool]["pre"]["mean"])))
    axes[0][0].set_ylabel("ROC-AUC (S_main, predykcje OOF)")
    axes[0][-1].legend(fontsize=7, loc="lower right")
    def thousands(v: int) -> str:
        return f"{v:,}".replace(",", " ")  # polski zapis: 36 893

    fig.suptitle(f"F1. Informacja o patogenności w warstwach DNA-GPT — {thousands(n)} wariantów, "
                 f"{thousands(n_genes)} genów", fontsize=10)
    fig.tight_layout()
    paths = [out / "F1_layers.png", out / "F1_layers.pdf"]
    fig.savefig(paths[0], dpi=300)
    fig.savefig(paths[1])
    plt.close(fig)
    return paths


ROC_STYLES = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1))]


def _pl(value: float, fmt: str = ".3f") -> str:
    """Liczba w polskim zapisie (przecinek dziesiętny) — tylko liczba, nie cały podpis."""
    return format(value, fmt).replace(".", ",")


def plot_f3(rocs: dict[str, dict[str, Any]], perm_aucs: Any, observed: float, p_value: float, n: int,
            n_b: int, n_p: int, out_dir: str | Path, name: str = "F3_timetest",
            title: str = "F3. Test czasowy: historyczne VUS") -> list[Path]:
    """F3: krzywe ROC (metoda główna i komparatory) + histogram AUC z permutacji z AUC obserwowanym.

    `rocs`: nazwa → {"fpr", "tpr", "auc", "label"}; pierwsza pozycja to metoda główna.
    """
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig, (ax, ah) = plt.subplots(1, 2, figsize=(11, 4.4))
    for i, (key, r) in enumerate(rocs.items()):
        ax.plot(r["fpr"], r["tpr"], linestyle=ROC_STYLES[i % len(ROC_STYLES)], linewidth=1.8 if i == 0 else 1.0,
                color=COLORS["pre"] if i == 0 else None,
                label=f"{r.get('label', key)} (AUC {_pl(r['auc'])})")
    ax.plot([0, 1], [0, 1], color="black", linewidth=0.6, alpha=0.5)
    ax.set_xlabel("odsetek fałszywie dodatnich")
    ax.set_ylabel("odsetek prawdziwie dodatnich")
    ax.set_title("Krzywe ROC", fontsize=10)
    ax.legend(fontsize=7, loc="lower right")
    ah.hist(list(perm_aucs), bins=40, color=COLORS["rand"])
    ah.axvline(observed, color=COLORS["pre"], linewidth=2,
               label=f"AUC obserwowane {_pl(observed)} (p = {_pl(p_value, '.2g')})")
    ah.set_xlabel("ROC-AUC po permutacji etykiet")
    ah.set_ylabel("liczba permutacji")
    ah.set_title("Metoda główna a przypadek", fontsize=10)
    ah.legend(fontsize=7)
    t = lambda v: f"{v:,}".replace(",", " ")
    fig.suptitle(f"{title} — {t(n)} wariantów ({t(n_b)} łagodnych, {t(n_p)} chorobotwórczych)", fontsize=10)
    fig.tight_layout()
    paths = [out / f"{name}.png", out / f"{name}.pdf"]
    fig.savefig(paths[0], dpi=300)
    fig.savefig(paths[1])
    plt.close(fig)
    return paths


# --- F2, F4, F5, F6 (OpenSpec e10-mutagenesis-figures) --------------------------------------------

def _save(fig: Any, out_dir: str | Path, name: str) -> list[Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    paths = [out / f"{name}.png", out / f"{name}.pdf"]
    fig.savefig(paths[0], dpi=300)
    fig.savefig(paths[1])
    plt.close(fig)
    return paths


def _thousands(v: int) -> str:
    return f"{v:,}".replace(",", " ")


def plot_f2(rocs: dict[str, dict[str, Any]], n: int, n_b: int, n_p: int, out_dir: str | Path,
            name: str = "F2_roc_S") -> list[Path]:
    """F2: krzywe ROC na `S_main` (predykcje OOF, wynik uśredniony po seedach); pierwsza = metoda główna."""
    fig, ax = plt.subplots(figsize=(5.8, 5.0))
    for i, (key, r) in enumerate(rocs.items()):
        ax.plot(r["fpr"], r["tpr"], linestyle=ROC_STYLES[i % len(ROC_STYLES)], linewidth=1.8 if i == 0 else 1.0,
                color=COLORS["pre"] if i == 0 else None, label=f"{r.get('label', key)} (AUC {_pl(r['auc'])})")
    ax.plot([0, 1], [0, 1], color="black", linewidth=0.6, alpha=0.5)
    ax.set_xlabel("odsetek fałszywie dodatnich")
    ax.set_ylabel("odsetek prawdziwie dodatnich")
    ax.legend(fontsize=6.5, loc="lower right")
    ax.set_title(f"F2. Krzywe ROC na S_main (predykcje OOF)\n{_thousands(n)} wariantów "
                 f"({_thousands(n_b)} łagodnych, {_thousands(n_p)} chorobotwórczych)", fontsize=9)
    fig.tight_layout()
    return _save(fig, out_dir, name)


def plot_f4(matrices: dict[str, list[list[int]]], out_dir: str | Path, name: str = "F4_confusion",
            method: str = "metoda główna") -> list[Path]:
    """F4: macierze pomyłek `[[TN, FP], [FN, TP]]` — liczba wariantów i udział w wierszu (prawdziwej klasie)."""
    fig, axes = plt.subplots(1, len(matrices), figsize=(4.3 * len(matrices), 4.0), squeeze=False)
    for ax, (title, m) in zip(axes[0], matrices.items()):
        rows = [[v / max(sum(r), 1) for v in r] for r in m]
        ax.imshow(rows, cmap="Blues", vmin=0, vmax=1)
        for i in range(2):
            for j in range(2):
                ax.text(j, i, f"{_thousands(int(m[i][j]))}\n{_pl(100 * rows[i][j], '.1f')}%", ha="center", va="center",
                        fontsize=10, color="white" if rows[i][j] > 0.6 else "black")
        ax.set_xticks([0, 1], ["łagodny", "chorobotwórczy"])
        ax.set_yticks([0, 1], ["łagodny", "chorobotwórczy"], rotation=90, va="center")
        ax.set_xlabel("decyzja sondy")
        ax.set_ylabel("klasa prawdziwa")
        ax.set_title(f"{title} — {_thousands(int(sum(map(sum, m))))} wariantów", fontsize=9)
    fig.suptitle(f"F4. Macierze pomyłek: {method}", fontsize=10)
    fig.tight_layout()
    return _save(fig, out_dir, name)


def learning_curve_data(logs: dict[str, Any], smooth: int, every: int) -> Any:
    """Dane F5 z logów treningu: strata treningowa (średnia krocząca, co `every` kroków) i walidacyjna."""
    import pandas as pd

    parts = []
    for model, log in logs.items():
        tr = log["train_loss"].rolling(int(smooth), min_periods=1).mean()
        keep = (log["step"] % int(every) == 0) | log["val_loss"].notna() | (log["step"] == log["step"].max())
        parts.append(pd.DataFrame({"model": model, "step": log["step"][keep].to_numpy(),
                                   "train_loss": tr[keep].to_numpy(), "val_loss": log["val_loss"][keep].to_numpy()}))
    return pd.concat(parts, ignore_index=True)


def plot_f5(data: Any, out_dir: str | Path, name: str = "F5_learning_curve", smooth: int = 200) -> list[Path]:
    """F5: krzywe uczenia modeli po pretrainingu; linia pozioma = ln 4 (zgadywanie jednej z 4 liter)."""
    import math

    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    shades = ["#1f5fa8", "#4f8fd0", "#8fb8e6"]
    for i, (model, d) in enumerate(data.groupby("model")):
        c = shades[i % len(shades)]
        ax.plot(d["step"], d["train_loss"], color=c, linewidth=0.9, alpha=0.8, label=f"{model}: strata treningowa")
        v = d.dropna(subset=["val_loss"])
        ax.plot(v["step"], v["val_loss"], "o-", color=c, markersize=2.5, linewidth=0.8, label=f"{model}: strata walidacyjna")
    ax.axhline(math.log(4), color="#c0392b", linestyle="--", linewidth=1, label=f"ln 4 = {_pl(math.log(4))} (zgadywanie)")
    ax.set_xlabel("krok treningu")
    ax.set_ylabel("strata (entropia krzyżowa, naty)")
    ax.set_title(f"F5. Krzywe uczenia DNA-GPT, 3 seedy (strata treningowa: średnia krocząca z {smooth} kroków)", fontsize=9)
    ax.legend(fontsize=6.5, ncol=2)
    fig.tight_layout()
    return _save(fig, out_dir, name)


F6_GROUPS = {"pre": "model po pretrainingu", "rand": "model losowy (kontrola)"}


def plot_f6_variant(maps: dict[str, Any], flank: int, title: str, out_dir: str | Path, name: str) -> list[Path]:
    """F6 dla jednego wariantu: mapy Δscore (litera × pozycja) dla `pre` i `rand` we wspólnej skali barw.

    `maps`: grupa → tablica (4, 2·flank+1) z NaN tam, gdzie zamiany nie ma (litera referencyjna, pozycja wariantu).
    """
    import numpy as np

    vmax = max(float(np.nanmax(np.abs(m))) for m in maps.values()) or 1e-6
    fig, axes = plt.subplots(len(maps), 1, figsize=(10, 1.9 * len(maps) + 0.9), squeeze=False, sharex=True)
    cmap = plt.get_cmap("RdBu_r").with_extremes(bad="#dddddd")
    im = None
    for ax, (g, m) in zip(axes[:, 0], maps.items()):
        im = ax.imshow(np.ma.masked_invalid(m), aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax,
                       extent=(-flank - 0.5, flank + 0.5, 3.5, -0.5), interpolation="nearest")
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_yticks(range(4), list("ACGT"))
        ax.set_ylabel("wstawiona litera")
        ax.set_title(F6_GROUPS.get(g, g), fontsize=9)
    axes[-1, 0].set_xlabel("pozycja względem wariantu (0 = wariant; szare = brak zamiany)")
    fig.suptitle(title, fontsize=9)
    fig.tight_layout(rect=(0, 0, 0.93, 0.95))
    cb = fig.colorbar(im, ax=axes[:, 0].tolist(), fraction=0.025, pad=0.02)
    cb.set_label("Δ wyniku sondy")
    return _save(fig, out_dir, name)


def plot_f6_summary(curve: Any, sd_ref: dict[str, float], n_variants: int, out_dir: str | Path,
                    name: str = "F6_mutagenesis_summary") -> list[Path]:
    """F6 zbiorczo: średnia po wariantach z max_b |Δscore| w funkcji odległości — bezwzględnie i w jednostkach SD."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.0))
    for g, d in curve.groupby("group"):
        c = COLORS.get(g, None)
        a1.plot(d["offset"], d["mean"], color=c, linewidth=1.3, label=F6_GROUPS.get(g, g))
        a2.plot(d["offset"], d["mean"] / sd_ref[g], color=c, linewidth=1.3, label=F6_GROUPS.get(g, g))
    for ax, yl in ((a1, "średnia z max |Δ wyniku|"), (a2, "to samo w jednostkach SD wyników na T")):
        ax.axvline(0, color="black", linewidth=0.6, alpha=0.6)
        ax.set_xlabel("pozycja względem wariantu")
        ax.set_ylabel(yl)
        ax.legend(fontsize=7)
    fig.suptitle(f"F6. Mutageneza in silico — {n_variants} wariantów T, analiza opisowa (asymetria lewo/prawo "
                 f"wynika częściowo z konstrukcji cechy)", fontsize=9)
    fig.tight_layout()
    return _save(fig, out_dir, name)
