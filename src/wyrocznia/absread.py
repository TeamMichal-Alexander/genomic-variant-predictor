"""Odczyt bezwzględnych stanów REF i ALT przy wariancie (OpenSpec `e7-abs-readout`).

Plan: `openspec/changes/e7-abs-readout/design.md` (R1–R7). Status: eksploracyjne.

Dotychczasowe sondy czytały Δ = h(ALT) − h(REF). Odejmowanie usuwa wspólny kontekst, a sygnał
trinukleotydu siedzi właśnie w kontekście. Tu sonda dostaje same stany: h(REF) i h(ALT) w pozycji
wariantu i tuż za nim (257 — pierwsza pozycja, która „widzi” lewego sąsiada, wariant i prawego
sąsiada naraz). Stan w pozycji 255 nie zawiera wariantu — służy do oddzielenia sygnału „miejsca”.
Warstwa każdego modelu z reguły D3, rejestr prób A1–A3 zamknięty w configu.
"""

from __future__ import annotations

import copy
import json
import time
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd
import torch

from wyrocznia import analysis as A
from wyrocznia import combined as CB
from wyrocznia import metrics as M
from wyrocznia import probe as P
from wyrocznia.extract import CAUSAL_TOL
from wyrocznia.model import DNAGPT
from wyrocznia.stage0 import mean_auc_ci, model_layers, site_check  # noqa: F401  (ponowne użycie)

REQUIRED = ("layer_rule", "seeds", "unseen_seeds", "offsets", "attempts", "aux", "wide_C_grid",
            "trinuc_features", "min_gain", "alpha", "out_dir")
#: blok → (okno, przesunięcie względem wariantu)
STATE_BLOCKS = {"ref_m1": ("ref", -1), "ref_0": ("ref", 0), "ref_p1": ("ref", 1),
                "alt_0": ("alt", 0), "alt_p1": ("alt", 1)}
TRINUC = "trinuc"
WIDE = "W"                      # sonda pomocnicza liczona siatką `wide_C_grid`
PREFIX = "S_main_abs"   # zgodność wstecz: prefiks plików dla S_main


# --- konfiguracja (R1, R3, R4) -------------------------------------------------------------------


def abs_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `abs_readout` z kontrolą kluczy, nazw bloków i przesunięć."""
    p = cfg["abs_readout"]
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"brak kluczy w sekcji abs_readout: {', '.join(missing)}")
    offs = [int(o) for o in p["offsets"]]
    for group in ("attempts", "aux"):
        for name, blocks in p[group].items():
            bad = [b for b in blocks if b != TRINUC and b not in STATE_BLOCKS]
            if bad:
                raise ValueError(f"{name}: nieznane bloki {bad}")
            lacking = [b for b in blocks if b in STATE_BLOCKS and STATE_BLOCKS[b][1] not in offs]
            if lacking:
                raise ValueError(f"{name}: bloki {lacking} wymagają pozycji spoza `offsets` {offs}")
    if set(p["attempts"]) & set(p["aux"]):
        raise ValueError("ta sama nazwa w `attempts` i `aux`")
    if not set(p["unseen_seeds"]) <= set(p["seeds"]):
        raise ValueError("`unseen_seeds` muszą być podzbiorem `seeds`")
    return p


def blocks_of(p: dict[str, Any], name: str) -> list[str]:
    """Bloki próby z rejestru albo sondy pomocniczej; inna nazwa = błąd (R3)."""
    for group in ("attempts", "aux"):
        if name in p[group]:
            return list(p[group][name])
    raise KeyError(f"próba {name!r} spoza rejestru {sorted(p['attempts'])} i sond pomocniczych {sorted(p['aux'])}")


# --- ekstrakcja (R2) --------------------------------------------------------------------------------


@torch.no_grad()
def extract_abs(model: DNAGPT, windows: np.ndarray, alt: np.ndarray, var_index: int, layer: int,
                offsets: Sequence[int], batch_pairs: int, progress: Callable | None = None) -> dict[str, Any]:
    """Stany warstwy `layer` okna REF i okna ALT na pozycjach wariant + offsets → `ref`, `alt` (N, k, d).

    REF i ALT w jednym przebiegu (jak `extract_pairs`). Kontrola przyczynowości: przed wariantem
    stany obu okien muszą być równe (próg `CAUSAL_TOL`).
    """
    windows, alt = np.asarray(windows), np.asarray(alt)
    if (windows[:, var_index] == alt).any():
        raise ValueError("ALT równe REF")
    pos = [var_index + int(o) for o in offsets]
    if min(pos) < 0 or max(pos) >= windows.shape[1]:
        raise ValueError(f"pozycje {pos} poza oknem")
    device = next(model.parameters()).device
    refs, alts, causal_max, n = [], [], 0.0, len(windows)
    for s in range(0, n, batch_pairs):
        r = torch.from_numpy(np.ascontiguousarray(windows[s:s + batch_pairs]).astype(np.int64))
        a = r.clone()
        a[:, var_index] = torch.from_numpy(alt[s:s + batch_pairs].astype(np.int64))
        b = len(r)
        _, _, hidden = model(torch.cat([r, a]).to(device), return_hidden=True)
        h = hidden[layer].float()
        causal = float((h[b:, :var_index] - h[:b, :var_index]).abs().max()) if var_index > 0 else 0.0
        if causal > CAUSAL_TOL:
            raise RuntimeError(f"złamana przyczynowość: |Δ| przed wariantem = {causal:.3g} > {CAUSAL_TOL}")
        causal_max = max(causal_max, causal)
        refs.append(h[:b, pos].cpu().numpy())
        alts.append(h[b:, pos].cpu().numpy())
        if progress is not None:
            progress(s + b, n)
    return {"ref": np.concatenate(refs), "alt": np.concatenate(alts), "causal_max": causal_max}


def site_delta(res: dict[str, Any], offsets: Sequence[int]) -> np.ndarray:
    """ALT − REF w pozycji wariantu — do kontroli zgodności z istniejącymi cechami `site`."""
    i = [int(o) for o in offsets].index(0)
    return res["alt"][:, i] - res["ref"][:, i]


def abs_paths(feat_dir: str | Path, set_name: str = "S_main") -> dict[str, Path]:
    """Ścieżki plików stanów dla zbioru `set_name` (domyślnie `S_main` — jak w E7)."""
    d, prefix = Path(feat_dir), f"{set_name}_abs"
    return {k: d / f"{prefix}_{k}.npy" for k in ("ref", "alt", "ids")} | {"meta": d / f"{prefix}_meta.json"}


def save_abs(feat_dir: str | Path, res: dict[str, Any], ids: Any, meta: dict[str, Any],
             set_name: str = "S_main") -> None:
    """Zapis stanów (float16) + ids w kolejności zbioru + meta (m.in. `offsets`)."""
    paths, ids = abs_paths(feat_dir, set_name), np.asarray(ids)
    if not (len(ids) == len(res["ref"]) == len(res["alt"])):
        raise ValueError(f"{len(ids)} identyfikatorów, a {len(res['ref'])} wierszy stanów")
    np.save(paths["ref"], res["ref"].astype(np.float16))
    np.save(paths["alt"], res["alt"].astype(np.float16))
    np.save(paths["ids"], ids)
    paths["meta"].write_text(json.dumps(meta, indent=1, ensure_ascii=False))


def abs_done(feat_dir: str | Path, set_name: str = "S_main") -> bool:
    return all(f.exists() for f in abs_paths(feat_dir, set_name).values())


# --- macierze prób (R3, R4) ---------------------------------------------------------------------------


def load_block(feat_dir: str | Path, block: str, ids: Any, offsets: Sequence[int],
               set_name: str = "S_main") -> np.ndarray:
    """Jeden blok stanów (N, d) z kontrolą kolejności wariantów."""
    paths = abs_paths(feat_dir, set_name)
    if not np.array_equal(np.load(paths["ids"]), np.asarray(ids)):
        raise ValueError(f"{paths['ids']}: inna kolejność wariantów niż w zbiorze {set_name}")
    which, off = STATE_BLOCKS[block]
    return np.asarray(np.load(paths[which], mmap_mode="r")[:, [int(o) for o in offsets].index(off)], dtype=np.float32)


def build_matrix(feat_root: str | Path, model: str, blocks: Sequence[str], ids: Any, offsets: Sequence[int],
                 trinuc_features: str, set_name: str = "S_main") -> np.ndarray:
    """Macierz sondy: bloki obok siebie w kolejności z configu (float32); `trinuc` z katalogu baseline'u."""
    parts = []
    for b in blocks:
        if b == TRINUC:
            parts.append(np.asarray(P.load_features(Path(feat_root) / trinuc_features, set_name, ids), dtype=np.float32))
        else:
            parts.append(load_block(Path(feat_root) / model, b, ids, offsets, set_name))
    return np.hstack(parts)


def col(name: str, model: str) -> str:
    return f"{name}|{model}"


def probe_cfg(cfg: dict[str, Any], p: dict[str, Any], name: str) -> dict[str, Any]:
    """Config sondy: dla `W` kopia z siatką `wide_C_grid`; `cfg` (i `probe.C_grid`) bez zmian."""
    if name != WIDE:
        return cfg
    c = copy.deepcopy(cfg)
    c["probe"]["C_grid"] = [float(v) for v in p["wide_C_grid"]]
    return c


def run_probes(p: dict[str, Any], layers: dict[str, int], feat_root: str | Path, s_main: pd.DataFrame,
               out_dir: str | Path, cfg: dict[str, Any], probe_fn: Callable = P.run_probe,
               log: Callable = print) -> dict[str, np.ndarray]:
    """Sondy rejestru i pomocnicze (nazwa × model) ze wznawianiem przez `run_state.json`; zwraca OOF."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ids = s_main["variation_id"].to_numpy()
    y, genes, folds = s_main["label"].to_numpy(), s_main["gene"].to_numpy(), s_main["fold"].to_numpy()
    state_path = out_dir / "run_state.json"
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    scores: dict[str, np.ndarray] = {}
    for z in list(p["attempts"]) + list(p["aux"]):
        blocks = blocks_of(p, z)
        c = probe_cfg(cfg, p, z)
        grid = list(P.probe_params(c)["C_grid"])
        for m, layer in layers.items():
            name = f"{z}_{m}"
            path = out_dir / P.oof_filename(name)
            done = state.get(name)
            if done and done.get("C_grid") == grid and done.get("blocks") == blocks and path.exists():
                log(f"  {name:<12} gotowe (pomijam)  AUC {done['summary']['auc']:.4f}")
            else:
                t0 = time.perf_counter()
                X = build_matrix(feat_root, m, blocks, ids, p["offsets"], p["trinuc_features"])
                res = probe_fn(X, y, genes, folds, ids=ids, cfg=c)
                P.save_oof(res, out_dir, name)
                s = {k: v for k, v in res.summary.items() if k != "confusion"}
                state[name] = {"C_grid": grid, "blocks": blocks, "n_features": int(X.shape[1]), "layer": layer,
                               "summary": CB._to_jsonable(s), "seconds": time.perf_counter() - t0}
                state_path.write_text(json.dumps(state, indent=1))
                log(f"  {name:<12} {X.shape[1]:>5} cech  AUC {s['auc']:.4f} [{s['ci_low']:.4f}; {s['ci_high']:.4f}]  "
                    f"C {s['C_per_fold']}  ({state[name]['seconds']:.0f} s)")
            oof = pd.read_parquet(path)
            if not np.array_equal(oof["variation_id"].to_numpy(), ids):
                raise ValueError(f"{path.name}: kolejność OOF ≠ S_main")
            scores[col(z, m)] = oof["score"].to_numpy()
    return scores


# --- analiza (R5, R6) -----------------------------------------------------------------------------------


def class_mean_auc(y: Any, score: Any, groups: Any) -> float:
    """AUC po zastąpieniu oceny wariantu średnią oceną jego grupy („między klasami”).

    Grupa = klasa trinukleotydu × fold, więc średnia liczona jest w obrębie jednego modelu OOF.
    Mówi, czy sonda poprawnie szereguje klasy, niezależnie od rozróżniania wariantów w klasie.
    """
    g = pd.Series(np.asarray(score, dtype=np.float64)).groupby(np.asarray(groups)).transform("mean").to_numpy()
    return float(M.auc(np.asarray(y), g))


def decomposition(y: Any, genes: Any, tri_groups: Any, scores: dict[str, np.ndarray], cols: Sequence[str]) -> dict[str, float]:
    """Średnio po kolumnach (seedach): AUC wewnątrz genów, wewnątrz klas trinuc × fold, między klasami."""
    f = lambda fn: float(np.mean([fn(scores[c]) for c in cols]))
    return {"within_gene": f(lambda s: CB.within_group_auc(y, s, genes)["auc"]),
            "within_trinuc": f(lambda s: CB.within_group_auc(y, s, tri_groups)["auc"]),
            "between_trinuc": f(lambda s: class_mean_auc(y, s, tri_groups))}


def confirm_rule(p1: dict[str, Any], p2: dict[str, Any], min_gain: float, alpha: float, p_key: str = "p_holm") -> dict[str, Any]:
    """Reguła R5: potwierdzony, gdy P1 ≥ min_gain przy p < alpha i CI P2 > 0."""
    ok = bool(p1["delta"] >= min_gain and p1[p_key] < alpha and p2["ci_low"] > 0)
    return {"confirmed": ok, "verdict": "odczyt bezwzględny potwierdzony" if ok else "odczyt bezwzględny niepotwierdzony"}


def analyze(y: Any, genes: Any, folds: Any, scores: dict[str, np.ndarray], p: dict[str, Any],
            down: dict[str, np.ndarray], trinuc: np.ndarray, combined_c: dict[str, np.ndarray],
            tri_classes: Any, n_boot: int, seed: int) -> dict[str, Any]:
    """P1 (próba − trinuc, Holm), P2 (`pre` − `rand`), P3 (próba − `down`), seedy niewidziane, rozkłady AUC, reguła R5.

    `scores`: kolumny `A|pre_sk`, `A|rand_sk` dla prób i sond pomocniczych; `down`: `pre_sk` → OOF
    sondy D3; `combined_c`: `pre_sk` → OOF istniejącej sondy trinuc + `pre` `down` (zestaw C z E4).
    """
    seeds, unseen = list(p["seeds"]), list(p["unseen_seeds"])
    attempts, aux = list(p["attempts"]), list(p["aux"])
    min_gain, alpha = float(p["min_gain"]), float(p["alpha"])
    pre, rand = [f"pre_s{k}" for k in seeds], [f"rand_s{k}" for k in seeds]
    pre_u, rand_u = [f"pre_s{k}" for k in unseen], [f"rand_s{k}" for k in unseen]
    allsc = {**scores, **{f"down|{m}": down[m] for m in pre}, **{f"C|{m}": combined_c[m] for m in pre}, "trinuc": trinuc}
    bm = A.boot_auc_matrix(y, allsc, genes, n_boot=n_boot, seed=seed)
    strip = CB._strip_boot
    tri_groups = CB.within_groups(tri_classes, folds)
    pair = lambda a, b: strip(A.pair_aggregate(bm, a, b))
    vs_tri = lambda a: pair(a, ["trinuc"] * len(a))
    cols = lambda z, ms: [col(z, m) for m in ms]

    def block(z: str) -> dict[str, Any]:
        return {"auc_pre": mean_auc_ci(bm, cols(z, pre)), "auc_rand": mean_auc_ci(bm, cols(z, rand)),
                "pre_minus_rand": pair(cols(z, pre), cols(z, rand)),
                "decomposition": {"pre": decomposition(y, genes, tri_groups, scores, cols(z, pre)),
                                  "rand": decomposition(y, genes, tri_groups, scores, cols(z, rand))}}

    res: dict[str, Any] = {}
    for z in attempts:
        b = block(z)
        res[z] = {**b, "P1": vs_tri(cols(z, pre)), "P2": b["pre_minus_rand"],
                  "P3": pair(cols(z, pre), [f"down|{m}" for m in pre]),
                  "unseen": {"auc_pre": mean_auc_ci(bm, cols(z, pre_u)), "auc_rand": mean_auc_ci(bm, cols(z, rand_u)),
                             "P1": vs_tri(cols(z, pre_u)), "P2": pair(cols(z, pre_u), cols(z, rand_u))}}
    for z, ph in zip(attempts, A.holm([res[z]["P1"]["p"] for z in attempts])):
        res[z]["P1"]["p_holm"] = ph

    best = max(attempts, key=lambda z: res[z]["auc_pre"]["auc"])
    rb = res[best]
    decision = {"best": best, **confirm_rule(rb["P1"], rb["P2"], min_gain, alpha),
                "unseen": confirm_rule(rb["unseen"]["P1"], rb["unseen"]["P2"], min_gain, alpha, p_key="p"),
                "winner_inflation": float(rb["P1"]["se_boot"] * np.sqrt(2 * np.log(len(attempts)))),
                "rule": f"P1(A*) ≥ {min_gain} przy p_Holm < {alpha} i CI P2(A*) > 0 (design R5); "
                        "dla seedów niewidzianych p bez korekty"}

    helpers: dict[str, Any] = {}
    for z in aux:
        h = block(z)
        h["vs_trinuc"] = vs_tri(cols(z, pre))
        if TRINUC in p["aux"][z]:          # sonda łączona: porównanie z zestawem C (trinuc + `pre` `down`)
            h["vs_C"] = pair(cols(z, pre), [f"C|{m}" for m in pre])
        same = [a for a in attempts if list(p["attempts"][a]) == list(p["aux"][z])]
        if same:                           # te same bloki co próba rejestru (inna siatka C): wrażliwość
            h["same_blocks_as"] = same[0]
            h["minus_attempt_pre"] = pair(cols(z, pre), cols(same[0], pre))
            h["minus_attempt_rand"] = pair(cols(z, rand), cols(same[0], rand))
        helpers[z] = h

    ref_dec = lambda sc: {"within_gene": CB.within_group_auc(y, sc, genes)["auc"],
                          "within_trinuc": CB.within_group_auc(y, sc, tri_groups)["auc"],
                          "between_trinuc": class_mean_auc(y, sc, tri_groups)}
    reference = {"trinuc": {**mean_auc_ci(bm, ["trinuc"]), "decomposition": ref_dec(trinuc)},
                 "down_pre": {**mean_auc_ci(bm, [f"down|{m}" for m in pre]),
                              "decomposition": decomposition(y, genes, tri_groups, {f"d|{m}": down[m] for m in pre}, [f"d|{m}" for m in pre])},
                 "C_pre": mean_auc_ci(bm, [f"C|{m}" for m in pre])}
    return {"attempts": res, "aux": helpers, "decision": decision, "reference": reference,
            "n_boot": n_boot, "boot_seed": seed}


# --- zapis --------------------------------------------------------------------------------------------------


def t6_rows(an: dict[str, Any], p: dict[str, Any]) -> list[dict[str, Any]]:
    """Wiersze tabeli T6: próby rejestru, potem sondy pomocnicze."""
    rows = []
    d3 = ("delta", "ci_low", "ci_high", "label")
    for kind, group in (("rejestr", "attempts"), ("pomocnicza", "aux")):
        for z, r in an[group].items():
            row = {"probe": z, "kind": kind, "blocks": " + ".join(p[group][z]),
                   "auc_pre": r["auc_pre"]["auc"], "auc_pre_ci_low": r["auc_pre"]["ci_low"],
                   "auc_pre_ci_high": r["auc_pre"]["ci_high"], "auc_rand": r["auc_rand"]["auc"],
                   **{f"pre_minus_rand_{k}": r["pre_minus_rand"][k] for k in d3}}
            tri = r["P1"] if group == "attempts" else r["vs_trinuc"]
            row |= {f"minus_trinuc_{k}": tri[k] for k in d3}
            row["minus_trinuc_p_holm"] = tri.get("p_holm")
            if group == "attempts":
                row |= {"minus_down_delta": r["P3"]["delta"], "unseen_auc_pre": r["unseen"]["auc_pre"]["auc"],
                        "unseen_minus_trinuc": r["unseen"]["P1"]["delta"], "unseen_pre_minus_rand": r["unseen"]["P2"]["delta"]}
            row |= {f"{k}_{g}": r["decomposition"][g][k] for g in ("pre", "rand")
                    for k in ("within_gene", "within_trinuc", "between_trinuc")}
            rows.append(row)
    return rows


def save_results(out_dir: str | Path, tables_dir: str | Path, report: dict[str, Any], rows: list[dict]) -> None:
    out_dir, tables_dir = Path(out_dir), Path(tables_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "abs.json").write_text(json.dumps(CB._to_jsonable(report), indent=1, ensure_ascii=False))
    pd.DataFrame(rows).to_csv(tables_dir / "T6_abs_readout.csv", index=False)
