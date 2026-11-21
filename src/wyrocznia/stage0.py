"""Etap 0: tanie sondy na rozszerzonym odczycie reprezentacji (OpenSpec `e6-stage0-probes`).

Plan: `openspec/changes/e6-stage0-probes/design.md` (S1–S7). Status: eksploracyjne.

Model jest przyczynowy: stan w pozycji wariantu (256) nie widzi prawego sąsiada. Sprawdzamy, czy
odczyt pozycji za wariantem (`near`, 257–259) i przebieg po nici komplementarnej (RC — wariant na
indeksie 255, lewy kontekst = oryginalny prawy flank) dają sondzie liniowej więcej informacji niż
pooling `down`. Warstwa każdego modelu z reguły D3, rejestr prób Z1–Z4 zamknięty w configu.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

from wyrocznia import analysis as A
from wyrocznia import combined as CB
from wyrocznia import metrics as M
from wyrocznia import probe as P
from wyrocznia.extract import CAUSAL_TOL
from wyrocznia.model import DNAGPT

REQUIRED = ("layer_rule", "seeds", "near_offsets", "attempts", "min_gain", "alpha", "out_dir")
OLD_BLOCKS = ("site", "down")                       # z istniejącej ekstrakcji (05_extract.py)
NEW_BLOCKS = ("near", "rc_site", "rc_down")          # z tej zmiany
PREFIX = "S_main_s0"                                 # pliki nowych cech w features/<tag>/
COMPLEMENT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)   # A↔T, C↔G, N zostaje


# --- konfiguracja (S1, S3) -------------------------------------------------------------------------


def stage0_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `stage0` z kontrolą kluczy i nazw bloków."""
    p = cfg["stage0"]
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"brak kluczy w sekcji stage0: {', '.join(missing)}")
    for name, blocks in p["attempts"].items():
        bad = [b for b in blocks if b not in OLD_BLOCKS + NEW_BLOCKS]
        if bad:
            raise ValueError(f"próba {name}: nieznane bloki {bad}")
    return p


def attempt_blocks(p: dict[str, Any], name: str) -> list[str]:
    """Bloki próby z rejestru; nazwa spoza rejestru = błąd (S3)."""
    if name not in p["attempts"]:
        raise KeyError(f"próba {name!r} spoza rejestru {sorted(p['attempts'])}")
    return list(p["attempts"][name])


def model_layers(rule_path: str | Path, seeds: Sequence[int]) -> dict[str, int]:
    """Model → warstwa z reguły D3 (`pre_s0` → L2, `rand_s0` → L1)."""
    rule = CB.read_layer_rule(rule_path)
    return {f"{g}_s{k}": int(rule[g][1]) for g in ("pre", "rand") for k in seeds}


# --- przebiegi modelu (S2) ---------------------------------------------------------------------------


def rc_windows(windows: np.ndarray, alt: np.ndarray, var_index: int) -> tuple[np.ndarray, np.ndarray, int]:
    """Odwrotny komplement okien REF i litery ALT; wariant ląduje na indeksie T − 1 − var_index."""
    w = np.asarray(windows)
    return COMPLEMENT[w[:, ::-1]], COMPLEMENT[np.asarray(alt)], w.shape[1] - 1 - var_index


def _pair_pass(model: DNAGPT, ref: np.ndarray, alt: np.ndarray, var: int, layer: int,
               device: str) -> tuple[torch.Tensor, torch.Tensor, float]:
    """REF i ALT w jednym przebiegu → Δ warstwy (b, T, d), log-prawdopodobieństwa REF, max |Δ| przed wariantem."""
    r = torch.from_numpy(np.ascontiguousarray(ref).astype(np.int64))
    a = r.clone()
    a[:, var] = torch.from_numpy(np.asarray(alt).astype(np.int64))
    b = len(r)
    logits, _, hidden = model(torch.cat([r, a]).to(device), return_hidden=True)
    h = hidden[layer]
    delta = (h[b:] - h[:b]).float()
    causal = float(delta[:, :var].abs().max()) if var > 0 else 0.0
    if causal > CAUSAL_TOL:
        raise RuntimeError(f"złamana przyczynowość: |Δ| przed wariantem = {causal:.3g} > {CAUSAL_TOL}")
    return delta, F.log_softmax(logits[:b].float(), dim=-1), causal


@torch.no_grad()
def extract_extended(model: DNAGPT, windows: np.ndarray, alt: np.ndarray, var_index: int, layer: int,
                     offsets: Sequence[int], batch_pairs: int, progress: Callable | None = None) -> dict[str, Any]:
    """Nowe bloki jednej warstwy: `near` (N, len(offsets), d), `rc_site`, `rc_down` (N, d), `rc_llr` (N,).

    `site_fwd` = Δ w pozycji wariantu z przebiegu do przodu — tylko do kontroli zgodności z
    istniejącymi cechami `site` (nie zapisywane jako nowy blok).
    """
    windows, alt = np.asarray(windows), np.asarray(alt)
    if (windows[:, var_index] == alt).any():
        raise ValueError("ALT równe REF")
    device = next(model.parameters()).device
    off = [int(o) for o in offsets]
    out: dict[str, list[np.ndarray]] = {k: [] for k in ("near", "site_fwd", "rc_site", "rc_down", "rc_llr")}
    causal_max = 0.0
    n = len(windows)
    for s in range(0, n, batch_pairs):
        w, a = windows[s:s + batch_pairs], alt[s:s + batch_pairs]
        d, _, c1 = _pair_pass(model, w, a, var_index, layer, device)
        out["site_fwd"].append(d[:, var_index].cpu().numpy())
        out["near"].append(d[:, [var_index + o for o in off]].cpu().numpy())
        rw, ra, rv = rc_windows(w, a, var_index)
        d, lp, c2 = _pair_pass(model, rw, ra, rv, layer, device)
        out["rc_site"].append(d[:, rv].cpu().numpy())
        out["rc_down"].append(d[:, rv:].mean(dim=1).cpu().numpy())
        rows = torch.arange(len(rw), device=lp.device)
        ref_l = torch.from_numpy(rw[:, rv].astype(np.int64)).to(lp.device)
        alt_l = torch.from_numpy(ra.astype(np.int64)).to(lp.device)
        out["rc_llr"].append((lp[rows, rv - 1, alt_l] - lp[rows, rv - 1, ref_l]).cpu().numpy())
        causal_max = max(causal_max, c1, c2)
        if progress is not None:
            progress(s + len(w), n)
    res: dict[str, Any] = {k: np.concatenate(v) for k, v in out.items()}
    res["causal_max"] = causal_max
    return res


def site_check(new_site: np.ndarray, old_site: np.ndarray) -> float:
    """Maks. |Δ_nowe − Δ_stare| w pozycji wariantu; błąd, gdy przekracza tolerancję float16."""
    old = np.asarray(old_site, dtype=np.float32)
    diff = np.abs(np.asarray(new_site, dtype=np.float32) - old)
    if not np.all(diff <= 1e-2 + 1e-2 * np.abs(old)):
        raise ValueError(f"Δ w pozycji wariantu ≠ istniejące `site` (maks. różnica {float(diff.max()):.3g})")
    return float(diff.max())


def ext_paths(feat_dir: str | Path) -> dict[str, Path]:
    d = Path(feat_dir)
    return {k: d / f"{PREFIX}_{k}.npy" for k in ("near", "rc_site", "rc_down", "rc_llr", "ids")} | \
        {"meta": d / f"{PREFIX}_meta.json"}


def save_extended(feat_dir: str | Path, res: dict[str, Any], ids: Any, meta: dict[str, Any]) -> None:
    """Zapis nowych bloków (float16; LLR float32) + ids w kolejności `S_main` + meta."""
    paths = ext_paths(feat_dir)
    ids = np.asarray(ids)
    if len(ids) != len(res["near"]):
        raise ValueError(f"{len(ids)} identyfikatorów, a {len(res['near'])} wierszy cech")
    for k in ("near", "rc_site", "rc_down"):
        np.save(paths[k], res[k].astype(np.float16))
    np.save(paths["rc_llr"], res["rc_llr"].astype(np.float32))
    np.save(paths["ids"], ids)
    paths["meta"].write_text(json.dumps(meta, indent=1, ensure_ascii=False))


def ext_done(feat_dir: str | Path) -> bool:
    return all(p.exists() for p in ext_paths(feat_dir).values())


# --- budowa macierzy prób (S3) ----------------------------------------------------------------------------


def load_new(feat_dir: str | Path, key: str, ids: Any) -> np.ndarray:
    """Nowy blok z kontrolą kolejności wariantów; `near` spłaszczone do (N, k·d)."""
    paths = ext_paths(feat_dir)
    if not np.array_equal(np.load(paths["ids"]), np.asarray(ids)):
        raise ValueError(f"{paths['ids']}: inna kolejność wariantów niż w S_main")
    X = np.load(paths[key])
    return X.reshape(len(X), -1)


def build_attempt(feat_dir: str | Path, blocks: Sequence[str], layer: int, ids: Any) -> np.ndarray:
    """Macierz próby: bloki obok siebie, w kolejności z rejestru (float32)."""
    parts = []
    for b in blocks:
        if b in OLD_BLOCKS:
            parts.append(np.asarray(P.load_features(feat_dir, "S_main", ids, pool=b, layer=layer), dtype=np.float32))
        else:
            parts.append(load_new(feat_dir, b, ids).astype(np.float32))
    return np.hstack(parts)


def col(attempt: str, model: str) -> str:
    return f"{attempt}|{model}"


def run_attempts(p: dict[str, Any], layers: dict[str, int], feat_root: str | Path, s_main: pd.DataFrame,
                 out_dir: str | Path, cfg: dict[str, Any], probe_fn: Callable = P.run_probe,
                 log: Callable = print) -> dict[str, np.ndarray]:
    """24 sondy (próba × model) ze wznawianiem przez `run_state.json`; zwraca wyniki OOF."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    grid = list(P.probe_params(cfg)["C_grid"])
    ids = s_main["variation_id"].to_numpy()
    y, genes, folds = s_main["label"].to_numpy(), s_main["gene"].to_numpy(), s_main["fold"].to_numpy()
    state_path = out_dir / "run_state.json"
    state = json.loads(state_path.read_text()) if state_path.exists() else {}
    scores: dict[str, np.ndarray] = {}
    for z in p["attempts"]:
        blocks = attempt_blocks(p, z)
        for m, layer in layers.items():
            name = f"{z}_{m}"
            path = out_dir / P.oof_filename(name)
            done = state.get(name)
            if done and done.get("C_grid") == grid and path.exists():
                log(f"  {name:<12} gotowe (pomijam)  AUC {done['summary']['auc']:.4f}")
            else:
                t0 = time.perf_counter()
                X = build_attempt(Path(feat_root) / m, blocks, layer, ids)
                res = probe_fn(X, y, genes, folds, ids=ids, cfg=cfg)
                P.save_oof(res, out_dir, name)
                s = {k: v for k, v in res.summary.items() if k != "confusion"}
                state[name] = {"C_grid": grid, "n_features": int(X.shape[1]), "layer": layer,
                               "summary": CB._to_jsonable(s), "seconds": time.perf_counter() - t0}
                state_path.write_text(json.dumps(state, indent=1))
                log(f"  {name:<12} {X.shape[1]:>5} cech  AUC {s['auc']:.4f} [{s['ci_low']:.4f}; "
                    f"{s['ci_high']:.4f}]  ({state[name]['seconds']:.0f} s)")
            oof = pd.read_parquet(path)
            if not np.array_equal(oof["variation_id"].to_numpy(), ids):
                raise ValueError(f"{path.name}: kolejność OOF ≠ S_main")
            scores[col(z, m)] = oof["score"].to_numpy()
    return scores


# --- analiza (S4, S5) -----------------------------------------------------------------------------------


def mean_auc_ci(bm: A.BootMatrix, cols: Sequence[str]) -> dict[str, float]:
    """Średnie AUC kolumn (seedów) z CI z bootstrapu średniej."""
    b = np.mean([bm.column(c) for c in cols], axis=0)
    lo, hi = np.nanpercentile(b, [2.5, 97.5])
    return {"auc": float(np.mean([bm.point[c] for c in cols])), "ci_low": float(lo), "ci_high": float(hi)}


def go_rule(g1: dict[str, Any], g3: dict[str, Any], min_gain: float, alpha: float) -> dict[str, Any]:
    """Reguła S5: etap 1 uzasadniony, gdy G1 ≥ min_gain przy p_Holm < alpha i CI G3 > 0."""
    ok = bool(g1["delta"] >= min_gain and g1["p_holm"] < alpha and g3["ci_low"] > 0)
    return {"go": ok, "verdict": "etap 1 uzasadniony" if ok else
            "lepszy odczyt nie wystarcza — etap 1 w tej formie nieuzasadniony"}


def analyze(y: Any, genes: Any, folds: Any, scores: dict[str, np.ndarray], attempts: Sequence[str],
            seeds: Sequence[int], down: dict[str, np.ndarray], trinuc: np.ndarray, tri_classes: Any,
            n_boot: int, seed: int, min_gain: float, alpha: float) -> dict[str, Any]:
    """G1 (próba − `down`, Holm), G2 (próba − trinuc), G3 (`pre` − `rand`), AUC wewnątrz klas, S5.

    `scores`: kolumny `Z|pre_sk`, `Z|rand_sk`; `down`: `pre_sk` → OOF sondy D3 (L2 `down`).
    """
    pre = [f"pre_s{k}" for k in seeds]
    rand = [f"rand_s{k}" for k in seeds]
    allsc = {**scores, **{f"down|{m}": down[m] for m in pre}, "trinuc": trinuc}
    bm = A.boot_auc_matrix(y, allsc, genes, n_boot=n_boot, seed=seed)
    strip = CB._strip_boot
    res: dict[str, Any] = {}
    for z in attempts:
        zp, zr = [col(z, m) for m in pre], [col(z, m) for m in rand]
        res[z] = {"auc_pre": mean_auc_ci(bm, zp), "auc_rand": mean_auc_ci(bm, zr),
                  "G1": strip(A.pair_aggregate(bm, zp, [f"down|{m}" for m in pre])),
                  "G2": strip(A.pair_aggregate(bm, zp, ["trinuc"] * len(zp))),
                  "G3": strip(A.pair_aggregate(bm, zp, zr))}
    for z, ph in zip(attempts, A.holm([res[z]["G1"]["p"] for z in attempts])):
        res[z]["G1"]["p_holm"] = ph

    groups = CB.within_groups(tri_classes, folds)
    wcols = [col(z, m) for z in attempts for m in pre + rand]
    bmw, _ = CB.boot_within_matrix(y, {c: scores[c] for c in wcols}, groups, genes, n_boot=n_boot, seed=seed)
    for z in attempts:
        zp, zr = [col(z, m) for m in pre], [col(z, m) for m in rand]
        res[z]["within_trinuc"] = {"pre": mean_auc_ci(bmw, zp), "rand": mean_auc_ci(bmw, zr),
                                   "pre_minus_rand": strip(A.pair_aggregate(bmw, zp, zr))}

    best = max(attempts, key=lambda z: res[z]["auc_pre"]["auc"])
    g1, g2, g3 = res[best]["G1"], res[best]["G2"], res[best]["G3"]
    decision = {"best": best, **go_rule(g1, g3, min_gain, alpha), "beats_trinuc": bool(g2["ci_low"] > 0),
                "winner_inflation": float(g1["se_boot"] * np.sqrt(2 * np.log(len(attempts)))),
                "rule": f"G1(Z*) ≥ {min_gain} przy p_Holm < {alpha} i CI G3(Z*) > 0 (design S5)"}
    return {"attempts": res, "decision": decision,
            "reference": {"down_pre": mean_auc_ci(bm, [f"down|{m}" for m in pre]),
                          "trinuc": mean_auc_ci(bm, ["trinuc"])},
            "n_boot": n_boot, "boot_seed": seed}


# --- diagnostyka (S6) ------------------------------------------------------------------------------------


def decode_trinuc(classes: Any) -> dict[str, np.ndarray]:
    """Indeks klasy (`baselines.trinuc_features`) → litery: przed, REF, ALT, po."""
    c = np.asarray(classes, dtype=np.int64)
    alt_rank, rest = c % 3, c // 3
    ref, rest = rest % 4, rest // 4
    after, before = rest % 4, rest // 4
    alt = alt_rank + (alt_rank >= ref)
    return {"before": before, "ref": ref, "alt": alt, "after": after}


def trinuc_groupings(classes: Any) -> dict[str, np.ndarray]:
    """Klasy diagnostyczne: CpG (2), tranzycja/transwersja (2), typ zamiany (12), trinuc (192)."""
    t = decode_trinuc(classes)
    cpg = ((t["ref"] == 1) & (t["after"] == 2)) | ((t["ref"] == 2) & (t["before"] == 1))
    ts = ((t["ref"] + t["alt"]) % 2 == 0)        # A(0)↔G(2), C(1)↔T(3)
    return {"cpg": cpg.astype(np.int64), "transition": ts.astype(np.int64),
            "substitution_12": t["ref"] * 4 + t["alt"], "trinuc_192": np.asarray(classes, dtype=np.int64)}


def class_rate_oof(classes: Any, y: Any, folds: Any) -> np.ndarray:
    """Ocena wariantu z foldu k = (P + 1) / (n + 2) jego klasy w foldach ≠ k (bez przecieku)."""
    classes, y, folds = (np.asarray(v, dtype=np.int64) for v in (classes, y, folds))
    n_cls = int(classes.max()) + 1
    score = np.empty(len(y))
    for k in np.unique(folds):
        tr, te = folds != k, folds == k
        pos = np.bincount(classes[tr], weights=y[tr], minlength=n_cls)
        cnt = np.bincount(classes[tr], minlength=n_cls)
        score[te] = (pos[classes[te]] + 1) / (cnt[classes[te]] + 2)
    return score


def diag_trinuc(y: Any, genes: Any, folds: Any, tri_classes: Any, n_boot: int, seed: int) -> dict[str, Any]:
    """AUC OOF częstości klasy dla każdej grupy diagnostycznej (S6, D-trinuc)."""
    sc = {g: class_rate_oof(c, y, folds) for g, c in trinuc_groupings(tri_classes).items()}
    bm = A.boot_auc_matrix(y, sc, genes, n_boot=n_boot, seed=seed)
    return {g: mean_auc_ci(bm, [g]) for g in sc}


def diag_llr(y: Any, genes: Any, folds: Any, llr: dict[str, dict[str, np.ndarray]], tri_classes: Any,
             n_boot: int, seed: int) -> dict[str, Any]:
    """AUC +LLR przód, RC i suma (średnio po seedach `pre` i `rand`), ogółem i wewnątrz klas (S6, D-LLR).

    `llr`: model → {"fwd": …, "rc": …}. AUC ze znakiem „−” = 1 − AUC „+”.
    """
    sc: dict[str, np.ndarray] = {}
    for m, d in llr.items():
        sc[f"fwd|{m}"], sc[f"rc|{m}"], sc[f"sum|{m}"] = d["fwd"], d["rc"], d["fwd"] + d["rc"]
    bm = A.boot_auc_matrix(y, sc, genes, n_boot=n_boot, seed=seed)
    groups = CB.within_groups(tri_classes, folds)
    out: dict[str, Any] = {}
    for g in ("pre", "rand"):
        ms = [m for m in llr if m.startswith(g)]
        for kind in ("fwd", "rc", "sum"):
            cols = [f"{kind}|{m}" for m in ms]
            a = mean_auc_ci(bm, cols)
            w = float(np.mean([CB.within_group_auc(y, sc[c], groups)["auc"] for c in cols]))
            out[f"{g}_{kind}"] = {**a, "auc_minus": 1 - a["auc"], "within_trinuc": w}
    return out


# --- zapis --------------------------------------------------------------------------------------------------


def t5_rows(an: dict[str, Any], p: dict[str, Any]) -> list[dict[str, Any]]:
    """Wiersze tabeli T5 (jedna próba)."""
    rows = []
    for z, r in an["attempts"].items():
        rows.append({
            "attempt": z, "blocks": " + ".join(p["attempts"][z]),
            "auc_pre": r["auc_pre"]["auc"], "auc_pre_ci_low": r["auc_pre"]["ci_low"],
            "auc_pre_ci_high": r["auc_pre"]["ci_high"], "auc_rand": r["auc_rand"]["auc"],
            **{f"{g}_{k}": r[g][k] for g in ("G1", "G2", "G3") for k in ("delta", "ci_low", "ci_high", "label")},
            "G1_p_holm": r["G1"]["p_holm"], "within_trinuc_pre": r["within_trinuc"]["pre"]["auc"],
            "within_trinuc_rand": r["within_trinuc"]["rand"]["auc"],
        })
    return rows


def save_results(out_dir: str | Path, tables_dir: str | Path, report: dict[str, Any], rows: list[dict]) -> None:
    out_dir, tables_dir = Path(out_dir), Path(tables_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tables_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "stage0.json").write_text(json.dumps(CB._to_jsonable(report), indent=1, ensure_ascii=False))
    pd.DataFrame(rows).to_csv(tables_dir / "T5_stage0.csv", index=False)
