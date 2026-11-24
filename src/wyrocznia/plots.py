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
