#!/usr/bin/env python
"""Writes viscous_corr.ipynb: hadrons from the stored hydro history with pi^{mu nu} and Pi
rebuilt from it (X-SCAPE HistoryViscous), against iSS on MUSIC's own surface; the cell-level
comparison with MUSIC; the checks of the C++ and GPU paths.  Reads results/; run from this
folder, then execute the notebook (jupyter nbconvert --to notebook --execute --inplace).

    python make_notebook.py && jupyter nbconvert --to notebook --execute --inplace viscous_corr.ipynb
"""
import nbformat as nbf

nb = nbf.v4.new_notebook()
md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell
C = []
C.append(md(r"""# Viscous corrections rebuilt from the stored hydro history

**Question.** A stored hydro history (an FNO prediction, or MUSIC's evolution on an output grid)
holds only $e$ and $\vec v$. A freeze-out surface found in it has $\pi^{\mu\nu} = \Pi = 0$, so iSS
samples without $\delta f$: protons −28 %, $\langle p_T\rangle$ +6–13 %, $v_2$, $v_3$ +12 %, +30 %.
Can the viscous terms be rebuilt from the history itself?

**Method** (X-SCAPE `HistoryViscous`, pyglacier `viscous_history.fill_viscous`; the full
description is in the GLACIER site's *The physics*, section 14): MUSIC's relaxation equations,

$$\tau_\Pi D\Pi + \Pi = -\zeta\theta - \delta_{\Pi\Pi}\tau_\Pi\Pi\theta,\qquad
\tau_\pi D\pi^{\mu\nu} + \pi^{\mu\nu} = (2\eta + \lambda_{\pi\Pi}\tau_\pi\Pi)\sigma^{\mu\nu} - \delta_{\pi\pi}\tau_\pi\pi^{\mu\nu}\theta,$$

integrated through the stored frames from $\pi = \Pi = 0$ with MUSIC's $\eta/s(T)$, $\zeta/s(T)$
(parametrization 3, from the production's XML), then interpolated to the surface cells.

**Data.** The grid check (`grid_check_AuAu_0_10`, 2026-12-19): 100 events of 0–10 % Au+Au,
`run_prod_jet.py` on the FNO training grid (64×64×32, 0.3875 fm, $\Delta\eta_s$ 0.3125, $\Delta\tau$ 0.1 fm/c),
MUSIC's own surfaces stored. MUSIC's stored history stands in for a perfect FNO.

**Variants** (same seeds, correlated sampling, 100 oversamples: differences are event by event):

| variant | surface | $\pi^{\mu\nu}$, $\Pi$ |
|---|---|---|
| `ref` | MUSIC's | MUSIC's: the correct answer |
| `ref_ideal` | MUSIC's | 0 |
| `ref_relax` | MUSIC's | rebuilt from the history (Python prototype, `scripts/ns_relax.py`) |
| `hist` | found in the history (old lab-$v_z$ interpolation) | 0 |
| `hist_relax` | found in the history (old interpolation) | rebuilt (prototype) |
| `hist_relax_ufix` | the history's, $u^\mu$ interpolated in Milne components | rebuilt (prototype) |
| **`hist_visc`** | the history's, **u^μ interpolated in Milne components** (X-SCAPE, on by default) | **rebuilt by X-SCAPE `HistoryViscous` (C++, CPU)**: both fixes, the released code |
| `hist_visc_gpu` | as `hist_visc` | the same on the GPU (CUDA) |

`hist_visc` is what the released code does (`make_surfaces.py hist_visc`, the FNO route's
`--viscous`). Background leg (`bulk_bg`), the medium alone. Errors: bootstrap over the 100
events (paired for ratios)."""))
C.append(code(r"""import json
import numpy as np
import matplotlib.pyplot as plt

SUMMARY = "results/summary_hist_visc.npz"
z = np.load(SUMMARY, allow_pickle=True)
LEG = "bg"
VARS = ["ref", "ref_ideal", "hist", "hist_relax", "hist_visc", "ref_relax"]
STYLE = {
    "ref":        dict(color="k", lw=2.0, label="ref: MUSIC surface + δf"),
    "ref_ideal":  dict(color="0.55", lw=1.4, ls="--", label="ref_ideal: MUSIC surface, no δf"),
    "hist":       dict(color="tab:red", lw=1.6, label="hist: history, no δf"),
    "hist_relax": dict(color="tab:blue", lw=1.4, ls="-.", label="hist_relax: history, rebuilt π, Π, old v_z interp."),
    "hist_visc":  dict(color="tab:purple", lw=2.2, label="hist_visc: history, Milne u, rebuilt π, Π (released)"),
    "ref_relax":  dict(color="tab:green", lw=1.4, ls=":", label="ref_relax: MUSIC surface, rebuilt π, Π"),
}
VARS = [v for v in VARS if f"had/{v}/{LEG}/dndeta" in z.files]
E = {k[6:]: z[k] for k in z.files if k.startswith("edges/")}
had = lambda v, name: z[f"had/{v}/{LEG}/{name}"]
N_EV = had("ref", "dndeta").shape[0]
rng = np.random.default_rng(7)
BOOT = rng.integers(0, N_EV, (300, N_EV))
BASE = "ref"                       # the ratios' denominator
print("variants:", VARS, "| events:", N_EV)
plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3, "font.size": 10})"""))
C.append(code(r"""def mean_and_ratio(f, v):
    '''f(v, idx) -> array over bins (an event-set statistic).  Returns value, its bootstrap
    error, the ratio to ref and its paired bootstrap error.'''
    allidx = np.arange(N_EV)
    val, ref = f(v, allidx), f(BASE, allidx)
    bv = np.array([f(v, i) for i in BOOT])
    br = np.array([f(v, i) / f(BASE, i) for i in BOOT])
    return val, bv.std(0), val / ref, br.std(0)

def band(ax, x, y, e, v, step=False):
    st = STYLE[v]
    ax.plot(x, y, **st)
    ax.fill_between(x, y - e, y + e, color=st["color"], alpha=0.18, lw=0)

def ratio_panel(ax, lo=None, hi=None):
    ax.axhline(1, color="k", lw=0.8)
    if lo is not None:
        ax.set_ylim(lo, hi)
    ax.set_ylabel(f"ratio to {BASE}")"""))
I_PLOTS = len(C)                   # sections 1-3: reused for section 8
C.append(md("## 1. Charged-hadron $dN/d\\eta$"))
C.append(code(r"""ee = E["ETA_EDGES"]; xc = 0.5 * (ee[1:] + ee[:-1]); dEta = np.diff(ee)   # dndeta = counts per bin
f = lambda v, i: had(v, "dndeta")[i].mean(0) / dEta
fig, (a0, a1) = plt.subplots(2, 1, figsize=(7.5, 6.5), sharex=True,
                             gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.05))
for v in VARS:
    y, e, r, er = mean_and_ratio(f, v)
    band(a0, xc, y, e, v); band(a1, xc, r, er, v)
a0.set_ylabel(r"$dN_{ch}/d\eta$"); a0.legend(fontsize=8, loc="lower center")
ratio_panel(a1, 0.85, 1.05); a1.set_xlabel(r"$\eta$")
a0.set_title("Au+Au 0–10 %, background leg: charged hadrons")
plt.savefig("results/fig_dNdeta.png", dpi=110, bbox_inches="tight"); plt.show()
mid = np.abs(xc) < 0.5
for v in VARS:
    y, e, r, er = mean_and_ratio(lambda v, i: np.array([(had(v, "dndeta")[i][:, mid] / dEta[mid]).mean()]), v)
    print(f"{v:12s} dNch/deta(|eta|<0.5) = {y[0]:7.1f}   ratio to ref {r[0]:.4f} ± {er[0]:.4f}")"""))
C.append(md("The history ends at $|\\eta_s|$ = 4.84 (the FNO grid), so all `hist*` variants lose hadrons beyond $|\\eta| \\approx 4$; that is the grid, not the viscous terms."))
C.append(md("## 2. Identified $dN/dp_T$ at $|y| < 0.5$ ($\\pi^\\pm$, $K^\\pm$, $p\\bar p$)"))
C.append(code(r"""pe = E["PT_EDGES"]; pc = 0.5 * (pe[1:] + pe[:-1])
names = [r"$\pi^+ + \pi^-$", r"$K^+ + K^-$", r"$p + \bar p$"]
fig, axs = plt.subplots(2, 3, figsize=(13, 6.5), sharex=True,
                        gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.05, wspace=0.25))
for s in range(3):
    f = lambda v, i, s=s: had(v, "ptspec")[i, s].mean(0)
    for v in VARS:
        y, e, r, er = mean_and_ratio(f, v)
        band(axs[0, s], pc, y, e, v); band(axs[1, s], pc, r, er, v)
    axs[0, s].set_yscale("log"); axs[0, s].set_title(names[s])
    ratio_panel(axs[1, s], 0.4 if s == 2 else 0.6, 1.6)
    axs[1, s].set_xlabel(r"$p_T$ [GeV]")
axs[0, 0].set_ylabel(r"$dN/dp_T$ [1/GeV]"); axs[0, 2].legend(fontsize=7.5)
plt.savefig("results/fig_dNdpT.png", dpi=110, bbox_inches="tight"); plt.show()"""))
C.append(code(r"""rows = []
for v in VARS:
    out = [v]
    for s, (a, b) in enumerate(((0, 1), (2, 3), (4, 5))):
        n = lambda v, i: np.array([had(v, "dndy")[i][:, [a, b]].sum()])
        m = lambda v, i: np.array([had(v, "sumpt")[i][:, [a, b]].sum() / had(v, "dndy")[i][:, [a, b]].sum()])
        _, _, rn, en = mean_and_ratio(n, v); _, _, rm, em = mean_and_ratio(m, v)
        out += [f"{100*(rn[0]-1):+6.2f}", f"{100*(rm[0]-1):+6.2f}"]
    rows.append(out)
print(f"{'shift vs ref [%]':14s} {'dN/dy pi':>9s} {'<pT> pi':>8s} {'dN/dy K':>8s} {'<pT> K':>7s} {'dN/dy p':>8s} {'<pT> p':>7s}")
for r in rows:
    print(f"{r[0]:14s} " + " ".join(f"{x:>8s}" for x in r[1:]))"""))
C.append(md(r"""## 3. $v_2\{2\}(p_T)$ and $v_3\{2\}(p_T)$, charged hadrons at $|\eta| < 1$

All oversamples of an event pooled, self-pairs removed:
$c_n = (|Q_n|^2 - N)/(N(N-1))$ over $0.2 < p_T < 3$ GeV,
$d_n(p_T) = (\mathrm{Re}\,Q_n(p_T)Q_n^* - N(p_T))/(N(p_T)(N-1))$,
$v_n\{2\}(p_T) = \langle d_n\rangle/\sqrt{\langle c_n\rangle}$ over events."""))
C.append(code(r"""ve = E["PTV_EDGES"]; vc = 0.5 * (ve[1:] + ve[:-1])

def vn_pt(v, i, n):
    ns = had(v, "n_samples")[i].astype(float)[:, None]
    Q = had(v, "Q")[i][:, n - 1, :] * ns
    N = had(v, "NQ")[i] * ns
    Qr, Nr = Q[:, -1], N[:, -1]
    c = (np.abs(Qr) ** 2 - Nr) / (Nr * (Nr - 1))
    d = ((Q[:, :-1] * np.conj(Qr)[:, None]).real - N[:, :-1]) / (N[:, :-1] * (Nr[:, None] - 1))
    return d.mean(0) / np.sqrt(c.mean())

fig, axs = plt.subplots(2, 2, figsize=(11, 6.5), sharex=True,
                        gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.05, wspace=0.22))
for k, n in enumerate((2, 3)):
    f = lambda v, i, n=n: vn_pt(v, i, n)
    for v in VARS:
        y, e, r, er = mean_and_ratio(f, v)
        band(axs[0, k], vc, y, e, v); band(axs[1, k], vc, r, er, v)
    axs[0, k].set_ylabel(rf"$v_{n}\{{2\}}(p_T)$")
    ratio_panel(axs[1, k], 0.7, 1.6 if n == 2 else 1.8)
    axs[1, k].set_xlabel(r"$p_T$ [GeV]")
axs[0, 0].legend(fontsize=7.5)
plt.savefig("results/fig_vn_pT.png", dpi=110, bbox_inches="tight"); plt.show()

def vn_int(v, i, n):
    ns = had(v, "n_samples")[i].astype(float)
    Q = had(v, "Q")[i][:, n - 1, -1] * ns; N = had(v, "NQ")[i][:, -1] * ns
    return np.array([np.sqrt(np.mean((np.abs(Q) ** 2 - N) / (N * (N - 1))))])
for v in VARS:
    s = []
    for n in (2, 3):
        y, e, r, er = mean_and_ratio(lambda v, i, n=n: vn_int(v, i, n), v)
        s.append(f"v{n}{{2}} = {y[0]:.4f}  ({100*(r[0]-1):+5.1f} ± {100*er[0]:.1f} %)")
    print(f"{v:12s} " + "   ".join(s))"""))
I_PLOTS_END = len(C)
C.append(md(r"""## 4. All variants against `ref`, and the jet leg

`hadron_table.py` (`scripts/`): shifts relative to `ref` in % at mid-rapidity, paired
bootstrap errors. The Navier–Stokes variants (`*_nsbulk`: $\Pi = -\zeta\theta$, $\pi = 0$) come
from an earlier summary; `table_nsbulk_vs_ref.txt`."""))
C.append(code(r"""for t in ("table_hist_visc_vs_ref.txt", "table_nsbulk_vs_ref.txt", "table_hist_visc_vs_ref_jet.txt"):
    print(open(f"results/{t}").read())"""))
C.append(md(r"""The jet leg (the medium with the jet's deposition) shifts like the background. The jet
*wake* (ΔE at |η| < 1, jet − background) is not restored: 20.6 GeV with the history's surface
against 23.2 GeV with `ref` (−11 %, per-event correlation 0.94), the same with or without the
viscous terms. That deficit belongs to the surface on the coarse grid, not to δf."""))
C.append(md(r"""## 5. Cell by cell against MUSIC

On MUSIC's own surface cells (|η_s| < 1 shown first), the history's $\pi^{\mu\nu}$ and $\Pi$
against the ones MUSIC wrote, weighted with the freeze-out volume: `M` MUSIC, `NS` the
history's value, `k` the fitted scale of the history's against MUSIC's, `cos` the direction of
$\pi^{\mu\nu}$, `res` the relative residual per cell. Navier–Stokes (`scripts/ns_cellcheck.py`)
first, then relaxation (`scripts/ns_relax.py`, the method `HistoryViscous` implements)."""))
C.append(code(r"""def show(path, n=12):
    lines = open(path).read().splitlines()
    print("\n".join(lines[:n]))
print("Navier-Stokes from the history:"); show("results/cells_navier_stokes_vs_music.txt")
print("\nRelaxed along the history:"); show("results/cells_relaxed_vs_music.txt")"""))
C.append(md(r"""Navier–Stokes is close for $\Pi$ ($\tau_\Pi \approx$ 0.2 fm/c at freeze-out) but not for
$\pi^{\mu\nu}$: $\tau_\pi \approx$ 1.5 fm/c, so the shear stress lags the fast early expansion and
Navier–Stokes overestimates it (3–10× before τ = 2 fm/c); at the hadron level it leaves
$v_2$, $v_3$ about 9 % and 24 % high (`hist_nsbulk` above). Relaxed, $\pi^{\mu\nu}$ has MUSIC's scale
(k = 1.00) and direction (cos 0.997) at |η_s| < 1, with 6–9 % residual per cell late and 15–20 %
early."""))
C.append(md(r"""## 6. Checks of the released code

- **C++ against the Python prototype** (`hist_visc` vs `hist_relax_ufix`, the same surfaces):
- **GPU against CPU** (`hist_visc_gpu` vs `hist_visc`, CUDA on the GB10):"""))
C.append(code(r"""print(open("results/table_hist_visc_vs_proto.txt").read()); print(open("results/table_gpu_vs_cpu.txt").read())"""))
C.append(md(r"""Also checked (see `README.md`): X-SCAPE's unit tests `history_viscous` (Bjorken flow reaches
the Navier–Stokes limits within 3 %, the GPU equals the CPU) and `evolution_milne_velocity`;
per cell the C++ path equals the prototype to 1e-6 (no temperature cut), the GPU the CPU to
1.2e-6 (π) and 8e-7 (Π); the FNO route (`run_fno_live.py --viscous`, MV_s2 live) runs end to end.
Time per surface: 0.5 s on 5 CPU threads, 0.07–0.14 s on the GPU (GB10)."""))
C.append(md(r"""## 7. Reading

- `ref_ideal` and `hist` show what is missing without viscous corrections: protons −28 %,
  spectra harder (⟨pT⟩ +6–13 %), $v_2$ and $v_3$ too large.
- `ref_relax` lies on `ref`: the rebuilt viscous terms are accurate on MUSIC's own surface
  (yields, ⟨pT⟩ within 0.5 %, $v_2$ +1 %, $v_3$ +3 %).
- `hist_relax` restores spectra and $v_n(p_T)$ on the history's surface, but its dN/dη fell with
  |η| and $v_n$ came out 4–5 % low: the lab-$v_z$ interpolation between η_s points, fixed in
  X-SCAPE (Milne components, on by default).
- **`hist_visc`** (the released code, both fixes): yields within 0.6 %, ⟨pT⟩ within 0.4 %,
  $v_2$ −1.0 ± 0.5 %, $v_3$ −0.1 ± 1.1 % against `ref`; dN/dη within 1.3 % up to |η| = 3. Beyond,
  the history's grid ends at |η_s| = 4.84. $v_4$ is not resolved with 100 events.
- Good enough for bulk yields, spectra, $v_2$, $v_3$ and the jet background; the wake from a
  history stays about 11 % low."""))
# ── 8. MUSIC vs the FNO, both run from the strings ───────────────────────────────────────
import copy
C.append(md(r"""## 8. MUSIC against the FNO with the viscous correction, both run from the strings

Sections 1–7 start from MUSIC's stored evolution. Here both routes run as normal jobs, from the
same 3D MC-Glauber strings: **the same seeds, so the same collisions and hard scatterings**
(the per-event multiplicities correlate at 0.99, the jets' pTHat are equal event by event).

| route | driver | hydro | freeze-out |
|---|---|---|---|
| `music` | `run_prod_jet_single.py` (`AuAu_JS_tune_AA22_3d.xml`) | MUSIC, its own grid | MUSIC's surface, **its own** $\pi^{\mu\nu}$, $\Pi$: the truth |
| `fno` | `run_fno_live.py` (`AuAu_0_10_fno_live_jet.xml`) | the strings to 0.7 fm/c by MUSIC, then **U400_s2** (four-velocity target, 400 training events) | X-SCAPE SurfaceFinder on the FNO grid, Milne $u$, $\pi^{\mu\nu}$, $\Pi$ **rebuilt** (`--viscous`) |

Au+Au 0–10 % (b < 4.7 fm), PythiaGun pTHat 30–40 GeV, MATTER + LBT, one hydro leg (no
liquefier: the FNO has no jet source), Colorless × 10, `--string-gpu`; 4 seeds (101–104) × 50
events, 100 iSS samples per event; on the M3 Max (MLX, Metal), 2026-12-20. Made by
`scripts/run_fno_vs_music.sh`, summarized by `scripts/fno_vs_music.py`
(`results/summary_fno_vs_music.npz`). Errors: bootstrap over the 200 events, paired."""))
C.append(code(r"""z = np.load("results/summary_fno_vs_music.npz", allow_pickle=True)
VARS, BASE = ["music", "fno"], "music"
STYLE.update({
    "music": dict(color="k", lw=2.0, label="MUSIC: its own surface + δf"),
    "fno":   dict(color="tab:purple", lw=2.2, label="FNO U400_s2: rebuilt π, Π (--viscous)"),
})
E = {k[6:]: z[k] for k in z.files if k.startswith("edges/")}
had = lambda v, name: z[f"had/{v}/{LEG}/{name}"]
N_EV = had("music", "dndeta").shape[0]
BOOT = np.random.default_rng(7).integers(0, N_EV, (300, N_EV))
meta = json.loads(str(z["meta"]))
m, f = had("music", "dndeta").sum(1), had("fno", "dndeta").sum(1)
print(f"events: {N_EV} per route, same pTHat event by event: {meta['same_pthat']}, "
      f"multiplicity correlation {np.corrcoef(m, f)[0, 1]:.3f}")"""))
import uuid
for c in copy.deepcopy(C[I_PLOTS:I_PLOTS_END]):
    c["id"] = uuid.uuid4().hex[:8]              # copies need their own cell ids
    src = c.source
    for a, b in (("## 1. ", "### 8.1 "), ("## 2. ", "### 8.2 "), ("## 3. ", "### 8.3 "),
                 ("results/fig_", "results/fig_fno_vs_music_"),
                 ("Au+Au 0–10 %, background leg: charged hadrons", "Au+Au 0–10 %: MUSIC vs FNO, charged hadrons"),
                 ("ratio_panel(a1, 0.85, 1.05)", "ratio_panel(a1, 0.9, 1.05)"),
                 ("ratio to ref", "ratio to MUSIC"), ("shift vs ref [%]", "vs MUSIC [%]")):
        src = src.replace(a, b)
    if "The history ends at" in src:
        src = ("The FNO grid ends at $|\\eta_s|$ = 4.84 (MUSIC's at 6), so the FNO loses hadrons "
               "beyond $|\\eta| \\approx 3$: the grid, as for `hist_visc` above.")
    c.source = src
    C.append(c)
C.append(md(r"""### 8.4 The jets' hadrons

Charged hadrons at $|\eta| < 1$ from Colorless on the final partons (recoils included), per
fragmentation: the same hard scatterings losing energy in MUSIC's medium or in the FNO's."""))
C.append(code(r"""je = z["edges/JET_PT_EDGES"]; jc = 0.5 * (je[1:] + je[:-1])
J = {v: z[f"jet/{v}/ptspec_ch"] for v in VARS}
fig, (a0, a1) = plt.subplots(2, 1, figsize=(7.5, 6), sharex=True,
                             gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.05))
for v in VARS:
    y, e, r, er = mean_and_ratio(lambda v, i: J[v][i].mean(0), v)
    band(a0, jc, y, e, v); band(a1, jc, r, er, v)
a0.set_yscale("log"); a0.set_xscale("log"); a0.set_ylabel(r"$dN/dp_T$ per fragmentation [1/GeV]")
a0.legend(fontsize=8); ratio_panel(a1, 0.6, 1.4); a1.set_xlabel(r"$p_T$ [GeV]")
a0.set_title("jet hadrons, charged, |η| < 1 (pTHat 30–40 GeV)")
plt.savefig("results/fig_fno_vs_music_jet_pT.png", dpi=110, bbox_inches="tight"); plt.show()
np.seterr(divide="ignore", invalid="ignore")      # empty high-pT bins in some resamples
for lo, hi in ((1, 4), (4, 10), (10, 40)):
    k = (je[:-1] >= lo) & (je[1:] <= hi)
    _, _, r, er = mean_and_ratio(lambda v, i: np.array([(J[v][i][:, k] * np.diff(je)[k]).sum(1).mean()]), "fno")
    print(f"jet hadrons {lo}-{hi} GeV: FNO/MUSIC {r[0]:.3f} ± {er[0]:.3f}")"""))
C.append(md(r"""### 8.5 Reading

- **The bulk:** the FNO route with the rebuilt viscous terms reproduces MUSIC's own freeze-out
  (with MUSIC's real $\pi^{\mu\nu}$, $\Pi$) to within about 0.5 % in $dN_{ch}/d\eta$, the
  identified yields and ⟨pT⟩, and within about 3 % in $v_2\{2\}$ and $v_3\{2\}$ (at 1.5–3σ);
  $v_4$ is not resolved. Without the correction the FNO's protons are ~28 % low and $v_2$, $v_3$
  12 % and 30 % high (sections 1–4: what the ideal freeze-out does).
- The integrated $v_n$ deficit comes from $p_T < 0.6$ GeV, where most hadrons are; above it
  $v_2(p_T)$ and $v_3(p_T)$ agree with MUSIC's within the errors.
- The $v_n$ deficit adds what the FNO itself loses (U400_s2 against MUSIC on the same grid:
  $v_2$ −0.7 ± 2.2 %, glacier-ml-fno's hadronic comparison) and what the coarse grid and the
  rebuilt fields lose (`hist_visc`: $v_2$ −1.0 ± 0.5 %).
- $dN/d\eta$ is within 1 % of MUSIC's up to $|\eta| = 2$, 2 % at 3, 3.5 % at 4: the FNO grid
  ends at $|\eta_s|$ = 4.84.
- **The jets:** the same hard scatterings in the FNO's medium give MUSIC's jet hadrons within
  the errors of 200 events above 4 GeV; at 1–4 GeV the FNO's are 4 ± 2 % fewer."""))
C.append(md(r"""### 8.6 Timing

**Two jobs side by side** (5 threads each, 10 of the 16 cores), 50 events per job, 100 iSS
samples, jets, seeds 101–102, the same events in every configuration: with the CPU defaults
(`--string-gpu` only) and with every GPU option (`--surface-gpu`, and for the FNO
`--viscous-gpu`). MUSIC4GPU runs its hydro on the GPU in both. Seconds per event = the job's wall
time (start-up included) over its events; events per hour = the two jobs together. This is not a
production throughput (4–5 jobs on all cores): a common benchmark of every speed-up is still to do.

The FNO's files record its stages per event. MUSIC records only each event's total, so its stages
come from a profiling run (`scripts/run_profile_music.sh`: 10-event jobs, 2 side by side, every
log line time-stamped, events 2–10); MUSIC finds its surface during the hydro, so the surface is
inside the hydro there. Made by `scripts/run_fno_vs_music.sh`, `scripts/run_fno_vs_music_timing.sh`
and `scripts/run_profile_music.sh`; read by `scripts/timing_fno_vs_music.py` and
`scripts/profile_music.py` (`results/timing_fno_vs_music.json`, `results/profile_music.json`)."""))
C.append(code(r"""T = json.load(open("results/timing_fno_vs_music.json"))
P = json.load(open("results/profile_music.json"))
print(f"seeds {T['seeds']}, {T['configs']['music']['jobs_side_by_side']} jobs side by side\n")
print(f"{'':72s} {'s/event':>8s} {'events/h':>9s}")
for k, c in T["configs"].items():
    print(f"{c['label']:72s} {c['s_per_event']:8.2f} {c['events_per_hour']:9.0f}")
print("\nMUSIC by stage [s/event] (profiling run, events 2-10):")
names = dict(strings="strings, init", hydro="hydro (+ surface)", handoff="hand-off", jets="jets (MATTER, LBT)",
             iss="iSS", rest="Colorless, output")
print(f"{'':14s}" + "".join(f"{names[k]:>20s}" for k in names) + f"{'total':>8s}")
for k in ("music", "music_sgpu"):
    st = P[k]["stages_s_per_event"]
    print(f"{k:14s}" + "".join(f"{st[s]:20.2f}" for s in names) + f"{P[k]['sum_s_per_event']:8.2f}")
for k, v in T["gpu_vs_cpu"].items():
    print(f"\n{k}: hadrons per event GPU/CPU {v['hadrons_per_event_ratio_min']:.5f}-"
          f"{v['hadrons_per_event_ratio_max']:.5f}, surface cells within {v['surface_cells_ratio_max_dev']:.0e}", end="")
print()

SEG = {  # key: label, colour, hatch
    "strings":  ("strings, init (MUSIC to 0.7 fm/c for the FNO)", "0.55", None),
    "hydro":    ("MUSIC hydro on the GPU (+ surface)", "tab:brown", None),
    "fno":      ("FNO prediction (MLX)", "tab:purple", None),
    "surface":  ("surface (FNO)", "tab:blue", None),
    "viscous":  ("viscous rebuild (FNO)", "tab:red", None),
    "handoff":  ("hand-off, load", "0.8", None),
    "jets":     ("jets (MATTER, LBT)", "tab:olive", None),
    "iss":      ("iSS (100 samples)", "tab:green", None),
    "out":      ("Colorless, output", "tab:pink", None),
    "fno_rest": ("jets, Colorless, output, start-up (FNO)", "tab:olive", "//"),
    "mus_rest": ("start-up, later events slower (MUSIC)", "white", "//"),
}
def parts(k):
    c = T["configs"][k]; tot = c["s_per_event"]
    if k.startswith("music"):
        st = P[k]["stages_s_per_event"]
        d = dict(strings=st["strings"], hydro=st["hydro"], handoff=st["handoff"], jets=st["jets"],
                 iss=st["iss"], out=st["rest"])
        d["mus_rest"] = tot - sum(d.values())
    else:
        st = c["stages_s_per_event"]
        d = dict(strings=st["string_stage"], fno=st["fno"], handoff=st["load"] + st["handoff"],
                 surface=st["surface"] - st["viscous"], viscous=st["viscous"], iss=st["iss"])
        d["fno_rest"] = tot - sum(d.values())
    return d
rows = ["music", "music_sgpu", "fno", "fno_gpu"]
fig, ax = plt.subplots(figsize=(8.5, 3.4))
seen = set()
for i, k in enumerate(rows):
    x = 0
    for key, v in parts(k).items():
        lab, col, h = SEG[key]
        ax.barh(i, v, left=x, color=col, hatch=h, edgecolor="0.3", lw=0.4,
                label=None if key in seen else lab)
        seen.add(key); x += v
    ax.text(x + 0.05, i, f"{x:.2f} s", va="center", fontsize=8)
ax.set_yticks(range(len(rows)), ["MUSIC", "MUSIC --surface-gpu", "FNO --viscous", "FNO, all GPU options"])
ax.invert_yaxis(); ax.set_xlim(0, 6.3)
ax.set_xlabel("wall time per event [s] (2 jobs side by side, M3 Max)")
ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1))
plt.savefig("results/fig_fno_vs_music_timing.png", dpi=110, bbox_inches="tight"); plt.show()"""))
C.append(md(r"""- **Two jobs side by side**, so not production throughput. Each route runs its expensive step
  on the shared GPU (MUSIC's hydro, the FNO's prediction), so more jobs could move the ratio
  either way.
- With every GPU option the FNO route makes **1.29×** MUSIC's events per hour (1.11× with the
  CPU defaults). MUSIC4GPU's hydro, on the GPU, is 3.7 s of a 4.7 s event; the FNO's prediction
  replaces it with 2.0–2.2 s (1.5–1.7 s with one job alone).
- The viscous rebuild costs 0.62 s per event on the CPU (13 % of the event), 0.11 s on the GPU;
  the GPU surface search saves another 0.3 s on the FNO grid.
- MUSIC's `--surface-gpu` saved 0.33 s per event in the 50-event jobs but 0.04 s in the profiling
  run, and reruns of the same events differ by ±0.2 s: not resolved here.
- **The order of the runs matters:** the Mac slows over its first minutes under load. MUSIC's
  first jobs (seeds 101–102, a cool machine) went from 4.9 s per event (events 1–10) to 5.5 s
  (41–50), with the multiplicity taken out: +0.08–0.10 s per 10 events, 4–5σ; the next MUSIC
  jobs (103–104, started warm) stayed flat at about 5.5 s, with the same growth of memory
  (4.4 to 9–10 GB per job), so not MUSIC itself. The FNO jobs ran warm and stayed flat. Warm
  against warm (seeds 103–104, CPU defaults): MUSIC 5.86 s per event, the FNO 4.76 s, **1.23×**
  instead of the 1.11× above; the configurations should be timed warmed up and interleaved.
- The GPU options leave the hadrons as they were: the same hadrons and surface cells per event
  as on the CPU, for both routes."""))
nb["cells"] = C
nb["metadata"]["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
nbf.write(nb, "viscous_corr.ipynb")
print("wrote viscous_corr.ipynb")
