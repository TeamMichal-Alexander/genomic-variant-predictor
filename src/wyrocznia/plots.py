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
