#!/usr/bin/env python3
"""ECG denoising: golden model, coefficient design and test-vector generator.

Pipeline (paper: Bakshi, Panigrahy, Das, "FPGA Based Digital Filters Design to Remove
Noise from ECG Signal", iSES 2021):
    noisy ECG -> [1] baseline removal  x[n-128] - MA256[n]
              -> [2] 38-tap equiripple FIR low-pass (30/40 Hz at 360 Hz)
              -> [3] 17-point, order-4 Savitzky-Golay FIR smoother
              -> denoised ECG

Number format: samples 16-bit signed (4096 = 1 mV), coefficients Q2.14 (16384 = 1.0).
Stages 2 and 3 round, shift right by 14 and saturate to 16 bits. The model below is
bit-exact with the Verilog in fir_fpga.v.

Usage:   python3 gen_ecg.py            (writes hex vectors, prints Verilog constants + metrics)
         python3 gen_ecg.py --paper    (low-pass designed with the paper's Table III weights)
"""
import sys
import numpy as np
from scipy import signal
import scipy.datasets as sd

FS = 360
M = 16
FRAC = 14
SCALE = 4096                  # counts per mV
N_RTL_ECG = 700               # ECG samples used in the RTL testbench
N_STRESS = 192                # full-scale step samples appended to test saturation
LPF_TAPS, SG_TAPS, SG_ORDER = 38, 17, 4
MA_N = 256
INT16_MAX, INT16_MIN = 32767, -32768


def sat(v):
    return max(INT16_MIN, min(INT16_MAX, int(v)))


# ----------------------------------------------------------------------------
# Coefficients
# ----------------------------------------------------------------------------
def design_lpf(paper_weights=False):
    w = [1.5, 80.0] if paper_weights else [1.0, 1.0]
    h = signal.remez(LPF_TAPS, [0, 30, 40, FS / 2], [1, 0], weight=w, fs=FS, maxiter=200)
    return np.round(h * (1 << FRAC)).astype(int)


def design_sg():
    h = signal.savgol_coeffs(SG_TAPS, SG_ORDER)
    return np.round(h * (1 << FRAC)).astype(int)


# ----------------------------------------------------------------------------
# Bit-exact stage models
# ----------------------------------------------------------------------------
def stage_baseline(x, n=MA_N):
    mem = [0] * n
    p, cnt, s = 0, 0, 0
    out, nsat = [], 0
    for xn in x:
        oldest = mem[p] if cnt >= n else 0
        mid = mem[(p + n // 2) % n] if cnt >= n // 2 else 0
        s = s + xn - oldest
        ma = (s + n // 2) >> int(np.log2(n))
        raw = mid - ma
        y = sat(raw)
        nsat += (y != raw)
        mem[p] = xn
        p = (p + 1) % n
        cnt = min(cnt + 1, n)
        out.append(y)
    return np.array(out, dtype=np.int64), nsat


def stage_fir(x, c):
    full = np.convolve(np.asarray(x, dtype=np.int64), np.asarray(c, dtype=np.int64))[: len(x)]
    shifted = (full + (1 << (FRAC - 1))) >> FRAC
    clipped = np.clip(shifted, INT16_MIN, INT16_MAX)
    return clipped, int(np.sum(clipped != shifted))


def run_chain(x, lpf, sg):
    bw, s1 = stage_baseline(x)
    lp, s2 = stage_fir(bw, lpf)
    sm, s3 = stage_fir(lp, sg)
    return bw, lp, sm, (s1, s2, s3)


# ----------------------------------------------------------------------------
# Data
# ----------------------------------------------------------------------------
def make_noisy(clean_mv, seed=7):
    n = len(clean_mv)
    t = np.arange(n) / FS
    rng = np.random.default_rng(seed)
    bw = 0.5 * np.sin(2 * np.pi * 0.15 * t) + 0.25 * np.sin(2 * np.pi * 0.33 * t)
    emg = rng.normal(0, 0.08, n)
    return clean_mv + bw + emg


def synth_ecg(n, bpm=75):
    """Clean synthetic ECG in mV: P, Q, R, S, T waves as Gaussians, no baseline."""
    rr = int(round(FS * 60.0 / bpm))
    t = (np.arange(rr) - rr // 3) / FS
    waves = [(0.15, -0.20, 0.025), (-0.10, -0.04, 0.010), (1.20, 0.0, 0.012),
             (-0.25, 0.04, 0.012), (0.30, 0.25, 0.040)]
    beat = sum(a * np.exp(-0.5 * ((t - c) / w) ** 2) for a, c, w in waves)
    reps = n // rr + 2
    return np.tile(beat, reps)[:n]


def to_counts(mv):
    return np.clip(np.round(mv * SCALE), INT16_MIN, INT16_MAX).astype(np.int64)


def metrics(ref, out):
    # a constant offset carries no diagnostic information and the baseline stage removes it,
    # so both signals are compared with their mean removed
    ref, out = np.asarray(ref, float), np.asarray(out, float)
    ref, out = ref - ref.mean(), out - out.mean()
    err = out - ref
    snr = 10 * np.log10(np.sum(ref ** 2) / np.sum(err ** 2))
    mse = np.mean(err ** 2)
    cor = np.corrcoef(ref, out)[0, 1]
    return snr, mse, cor


def delayed(clean, d):
    """clean delayed by d samples (d may end in .5)."""
    def sh(a, k):
        return np.concatenate([np.zeros(k), a[: len(a) - k]]) if k > 0 else a.copy()
    if abs(d - round(d)) < 1e-9:
        return sh(clean, int(round(d)))
    lo = int(np.floor(d))
    return 0.5 * (sh(clean, lo) + sh(clean, lo + 1))


def hexw(v, digits):
    return format(int(v) & ((1 << (4 * digits)) - 1), "0%dx" % digits)


def verilog_const(name, c):
    k = len(c)
    lines = ["localparam [%d*16-1:0] %s = {" % (k, name)]
    for i in range(k - 1, -1, -1):
        sep = "," if i > 0 else ""
        lines.append("    16'h%s%s  // w(%d) = %d" % (hexw(c[i], 4), sep, i, c[i]))
    lines.append("};")
    return "\n".join(lines)


def main():
    paper = "--paper" in sys.argv
    lpf = design_lpf(paper)
    sg = design_sg()
    ecg_mv = sd.electrocardiogram()                  # MIT-BIH record 208 excerpt, mV, 360 Hz

    # ---------- long evaluation (20 s, synthetic ECG with known clean reference) ----------
    n_eval = 7200
    clean = synth_ecg(n_eval)
    x = to_counts(make_noisy(clean))
    bw, lp, sm, sats = run_chain(x, lpf, sg)
    skip = 400
    d = 128 + (LPF_TAPS - 1) / 2 + (SG_TAPS - 1) / 2
    cc = to_counts(clean).astype(float)
    ref = delayed(cc, d)
    m_in = metrics(cc[skip:], x[skip:])
    m_bw = metrics(delayed(cc, 128)[skip:], bw[skip:])
    m_lp = metrics(delayed(cc, 128 + (LPF_TAPS - 1) / 2)[skip:], lp[skip:])
    m_out = metrics(ref[skip:], sm[skip:])

    print("lowpass design:", "paper weights 1.5/80" if paper else "equal weights")
    print("total group delay = %.1f samples = %.3f s" % (d, d / FS))
    print("saturation events in 20 s run (stage1, stage2, stage3):", sats)
    print("\n%-22s %9s %12s %8s" % ("synthetic ECG, 20 s", "SNR (dB)", "MSE (mV^2)", "COR"))
    for nm, m in (("noisy input", m_in), ("after baseline removal", m_bw), ("after low-pass", m_lp), ("final output", m_out)):
        print("%-22s %9.2f %12.5f %8.4f" % (nm, m[0], m[1] / SCALE ** 2, m[2]))

    # real MIT-BIH excerpt: the record has its own baseline, so measure only the added noise
    real = ecg_mv[:n_eval]
    xr = to_counts(make_noisy(real))
    _, _, smr, _ = run_chain(xr, lpf, sg)
    _, _, smc, _ = run_chain(to_counts(real), lpf, sg)
    added = (xr - to_counts(real))[skip:].astype(float)
    resid = (smr - smc)[skip:].astype(float)
    print("\nreal MIT-BIH record 208 excerpt, added noise: rms in %.4f mV -> rms out %.4f mV (%.1f dB lower)"
          % (np.sqrt(np.mean(added ** 2)) / SCALE, np.sqrt(np.mean(resid ** 2)) / SCALE,
             10 * np.log10(np.mean(added ** 2) / np.mean(resid ** 2))))

    # floating-point reference chain, to show quantization cost
    hf = signal.remez(LPF_TAPS, [0, 30, 40, FS / 2], [1, 0], weight=[1.5, 80.0] if paper else [1, 1], fs=FS, maxiter=200)
    sgf = signal.savgol_coeffs(SG_TAPS, SG_ORDER)
    xb = np.array(x, float)
    bwf = np.zeros_like(xb)
    for n in range(len(xb)):
        lo = max(0, n - MA_N + 1)
        ma = np.sum(xb[lo:n + 1]) / MA_N
        bwf[n] = (xb[n - 128] if n >= 128 else 0.0) - ma
    outf = signal.lfilter(sgf, 1, signal.lfilter(hf, 1, bwf))
    mf = metrics(ref[skip:], outf[skip:])
    print("float64 reference chain: SNR %.2f dB (fixed point: %.2f dB)" % (mf[0], m_out[0]))

    # ---------- RTL test vectors ----------
    seg = ecg_mv[: N_RTL_ECG]
    xin = to_counts(make_noisy(ecg_mv[:max(n_eval, N_RTL_ECG)]))[:N_RTL_ECG]
    stress = np.concatenate([np.full(64, INT16_MAX), np.full(64, INT16_MIN), np.full(64, INT16_MAX)])[:N_STRESS]
    vec = np.concatenate([xin, stress]).astype(np.int64)
    r_bw, r_lp, r_sm, r_sat = run_chain(vec, lpf, sg)
    print("\nRTL vector: %d samples (%d ECG + %d full-scale steps)" % (len(vec), N_RTL_ECG, len(stress)))
    print("saturation events inside the RTL vector (stage1, stage2, stage3):", r_sat)
    for nm, a in (("ecg_in.hex", vec), ("exp_bw.hex", r_bw), ("exp_lpf.hex", r_lp), ("exp_out.hex", r_sm)):
        with open(nm, "w") as f:
            f.writelines(hexw(v, 4) + "\n" for v in a)
    np.save("lpf_coeffs.npy", lpf)
    np.save("sg_coeffs.npy", sg)
    with open("coeffs_verilog.txt", "w") as f:
        f.write(verilog_const("LPF_COEFFS", lpf) + "\n\n" + verilog_const("SG_COEFFS", sg) + "\n")
    print("LPF sum = %d (16384 = unity), SG sum = %d" % (lpf.sum(), sg.sum()))
    print("max |coef| LPF %d, SG %d (limit 32767)" % (np.abs(lpf).max(), np.abs(sg).max()))


if __name__ == "__main__":
    main()
