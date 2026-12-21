#!/usr/bin/env python
"""Power spectra of the energy density for the zero-shot FNO super-resolution test (step 2a,
README.md): the backgrounds of the grid-check production at a few tau frames, MUSIC on its
grid (M), MUSIC refined spectrally 2,2,2 (M5, the fields of V5), and the FNO predictions of
superres_fno_predict.py (F0 on the training grid, F1-F3 zero-shot on refined grids) plus F4,
F0's output refined spectrally 2,2,2 afterwards.

    python superres_fno_spectra.py DATA/*_grid_00??.h5 --pred F0=DIR F1=DIR F2=DIR F3=DIR \\
        --out spectra_fno.npz

Spectra, all of e in GeV/fm^3 on the same box, so a mode number n is the same physical
wavenumber 2 pi n / L on every grid:
  transverse  P_perp(n) = <|FFT2_xy(e) / (nx ny)|^2>, averaged over the eta_s slices and the
              events, in integer bins of |n| = sqrt(nx'^2 + ny'^2)
  eta_s       P_eta(n)  = <|FFT_eta(e) / neta|^2>, averaged over the transverse cells (all of
              them, vacuum included) and the events, by |n|
The training grid resolves |n| < 32 transversely and |n| < 16 in eta_s; U800_s2's Fourier
layers keep |n| <= 16 and |n| <= 8.  The table prints band powers over M5's (M5: absolute), the last band (beyond the
training grid, where M5 has almost none) as the fraction of the field's total power.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))          # make_surfaces.py
import make_surfaces as M  # noqa: E402

BANDS_PERP = ((0, 0), (1, 8), (9, 16), (17, 31), (32, 64))
BANDS_ETA = ((0, 0), (1, 4), (5, 8), (9, 15), (16, 32))


def spectra(e):
    """(nx, ny, neta) -> (P_perp over |n| = 0..64, P_eta over |n| = 0..32), zero-padded."""
    nx, ny, ne = e.shape
    f = np.fft.fft2(e, axes=(0, 1)) / (nx * ny)
    p2 = (np.abs(f) ** 2).mean(axis=2)
    kx = np.fft.fftfreq(nx) * nx
    ky = np.fft.fftfreq(ny) * ny
    kr = np.rint(np.sqrt(kx[:, None] ** 2 + ky[None, :] ** 2)).astype(int)
    pp = np.bincount(kr.ravel(), weights=p2.ravel(), minlength=65)[:65]
    cnt = np.bincount(kr.ravel(), minlength=65)[:65]
    # power per mode summed in the ring (a ring holds more modes at large |n|): the total
    # power is the sum over rings, as Parseval's
    fe = np.fft.fft(e, axis=2) / ne
    pe = (np.abs(fe) ** 2).mean(axis=(0, 1))
    ke = np.abs(np.rint(np.fft.fftfreq(ne) * ne)).astype(int)
    pz = np.bincount(ke, weights=pe, minlength=33)[:33]
    return pp, pz, cnt


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("pairs", nargs="+")
    ap.add_argument("--pred", nargs="+", required=True, metavar="NAME=DIR")
    ap.add_argument("--tau-index", nargs="+", type=int, default=[1, 11, 31])
    ap.add_argument("--max-bg", type=int, default=None, help="backgrounds per file (default all)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    import h5py
    import hdf5plugin  # noqa: F401

    preds = dict(p.split("=", 1) for p in a.pred)
    names = ["M", "M5"] + list(preds) + (["F4"] if "F0" in preds else [])
    acc = {n: {it: [np.zeros(65), np.zeros(33)] for it in a.tau_index} for n in names}
    n_ev = 0
    for src in a.pairs:
        base = os.path.basename(src)
        fi = h5py.File(src, "r")
        grid = {k: float(fi.attrs[k]) for k in ("tau_min", "dtau", "x_min", "dx", "y_min", "dy",
                                                "eta_min", "deta")}
        fp = {n: h5py.File(os.path.join(d, base), "r") for n, d in preds.items()}
        n_bg = fi["arr_bg"].shape[0] if a.max_bg is None else min(a.max_bg, fi["arr_bg"].shape[0])
        for b in range(n_bg):
            for it in a.tau_index:
                m = fi["arr_bg"][b, ..., it]
                fields = {"M": m[0],
                          "M5": M.upsample_leg(m[..., None], grid, (2, 2, 2), "spectral")[0, ..., 0]}
                for n, f in fp.items():
                    x = f["arr_bg"][b, ..., it]
                    fields[n] = x[0]
                    if n == "F0":
                        fields["F4"] = M.upsample_leg(x[..., None], grid, (2, 2, 2),
                                                      "spectral")[0, ..., 0]
                for n, e in fields.items():
                    pp, pz, _ = spectra(e.astype(np.float64))
                    acc[n][it][0] += pp
                    acc[n][it][1] += pz
            n_ev += 1
        fi.close()
        for f in fp.values():
            f.close()
        print(f"{base}: {n_ev} backgrounds so far", flush=True)

    out = {"names": np.array(names), "tau_index": np.array(a.tau_index), "n_events": n_ev,
           "tau": grid["tau_min"] + grid["dtau"] * np.array(a.tau_index)}
    for n in names:
        out[f"perp_{n}"] = np.stack([acc[n][it][0] / n_ev for it in a.tau_index])
        out[f"eta_{n}"] = np.stack([acc[n][it][1] / n_ev for it in a.tau_index])
    np.savez(a.out, **out)

    for kind, bands in (("perp", BANDS_PERP), ("eta", BANDS_ETA)):
        print(f"\n{kind} power in bands of |n|: over M5's (M5 absolute), last band the fraction of "
              f"the total; {n_ev} backgrounds")
        for j, it in enumerate(a.tau_index):
            print(f"tau = {out['tau'][j]:.1f} fm/c")
            hdr = "  ".join(f"{lo:>2}-{hi:<2}" for lo, hi in bands)
            print(f"  {'':4s} {hdr}")
            ref = out[f"{kind}_M5"][j]
            for n in names:
                p = out[f"{kind}_{n}"][j]
                cells = []
                for i, (lo, hi) in enumerate(bands):
                    r, s = ref[lo:hi + 1].sum(), p[lo:hi + 1].sum()
                    if i == len(bands) - 1:          # beyond the training grid: M5 has ~none
                        cells.append(f"{s / p.sum():7.1e}")
                    elif n == "M5":
                        cells.append(f"{s:7.1e}")
                    else:
                        cells.append(f"{s / r:7.3f}" if r > 0 else "   -   ")
                print(f"  {n:4s} " + "  ".join(cells))
    print(f"\n-> {a.out}")


if __name__ == "__main__":
    main()
