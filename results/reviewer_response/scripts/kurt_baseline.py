#!/usr/bin/env python3
"""Literature baseline (R2-1), an ADAPTATION and not a faithful reproduction: generalised CUSUM of Kurt, Yilmaz and Wang, IEEE TIFS 14(2), 2019
(Algorithm 1; accepted manuscript arXiv:1803.00128v2), plus their non-parametric CUSUM benchmark.

What is exact: state and meter model, both Kalman filters, the four per-meter hypotheses with lower bounds
gamma and sigma_bar^2, the generalised log-likelihood ratio, the statistic, the reset of the post-change filter,
and sigma_v^2 = sigma_w^2 = 1e-4, A = I, lambda = 5, gamma = 0.022, sigma_bar^2 = 1e-2.
What is not: the paper says only that H (23 meters x 13 states) is "determined based on the IEEE-14 bus power
system". The meter list, scaling, x_0 and P_0 are not published. We use 20 branch flows + injections at buses 1-3
(DC model) and report two scalings. The published delays therefore cannot be reproduced number for number, and
this is NOT claimed. The comparison runs OUR detectors on THEIR linear model at the same false-alarm period.
The two filters and the statistics are vectorised over independent sequences.
Usage: kurt_baseline.py run | table
"""
import os, sys
import numpy as np, pandas as pd
import xmon_ext as X

OUT = os.path.join(X.REPO, "results", "reviewer_response", "literature_baseline"); os.makedirs(OUT, exist_ok=True)
SV2 = SW2 = 1e-4; LAM = 5; GAM = 0.022; SB2 = 1e-2; EXP = 46
T0, HOR, N_CAL, N_ATT, N_FA = 100, 200, 400, 400, 400


def h_matrix(scale):
    cd = X.get_ieee_case_data("case14"); br = np.asarray(cd["branch"], float)
    N = 14; A = np.zeros((len(br), N)); b = 1 / br[:, 3]
    A[np.arange(len(br)), br[:, 0].astype(int) - 1] = 1; A[np.arange(len(br)), br[:, 1].astype(int) - 1] = -1
    F = A if scale == "incidence" else b[:, None] * A
    inj = A.T @ F
    return np.vstack([F, inj[:3]])[:, 1:]              # 23 x 13, bus 1 reference


def hyp_terms(e):
    """Per-meter costs u0, uf, uj, ufj and MLEs (Proposition 1). e: (b, K, LAM).
    Each cost is min over the admissible attack parameters of LAM log s2 + sum (e-a)^2 / s2."""
    mean = e.mean(2); z = (e**2).sum(2)
    a = np.where(np.abs(mean) >= GAM, mean, np.where(mean >= 0, GAM, -GAM))
    za = ((e - a[:, :, None])**2).sum(2)
    var = lambda q: np.maximum(q / LAM, SW2 + SB2)       # variance under jamming, bounded below
    cost = lambda q, s2: LAM * np.log(s2) + q / s2
    u = np.stack([cost(z, SW2), cost(za, SW2), cost(z, var(z)), cost(za, var(za))])
    k = u.argmin(0)                                      # 0 none, 1 FDI, 2 jamming, 3 both
    ahat = np.where((k == 1) | (k == 3), a, 0.0)
    shat = np.where(k == 2, var(z) - SW2, np.where(k == 3, var(za) - SW2, 0.0))
    return u.min(0), ahat, shat


class Kurt:
    """Meters observe the same h_k' x five times per interval: the filters use the sufficient statistic
    (sample mean, variance SW2/LAM), which gives the same posterior as the stacked K*LAM model."""

    def __init__(self, H, b, x0):
        self.H, self.b = H, b; n = H.shape[1]
        self.x0 = np.repeat(x0[None], b, 0); self.x1 = self.x0.copy()
        self.P0 = np.repeat(np.eye(n)[None] * 1e-4, b, 0); self.P1 = self.P0.copy()
        self.g, self.np_ = np.zeros(b), np.zeros(b)

    def kf(self, x, P, y, r):
        S = self.H @ P @ self.H.T + np.eye(len(self.H)) * r[:, None, :]
        G = np.linalg.solve(S, self.H @ P).swapaxes(1, 2)
        inn = y - x @ self.H.T
        return x + np.einsum("bij,bj->bi", G, inn), P - G @ (self.H @ P), S, inn

    def step(self, Y):
        n = self.H.shape[1]; ym = Y.mean(2); r0 = np.full(ym.shape, SW2 / LAM)
        P0p, P1p, x1p, x0p = self.P0 + SV2 * np.eye(n), self.P1 + SV2 * np.eye(n), self.x1, self.x0
        # innovation statistics of the no-attack filter (full K*LAM dimensional)
        nis_extra = ((Y - ym[:, :, None])**2).sum((1, 2)) / SW2
        x0, P0, S, inn = self.kf(x0p, P0p, ym, r0)
        nis = np.einsum("bi,bi->b", inn, np.linalg.solve(S, inn[:, :, None])[:, :, 0]) + nis_extra
        rn = np.sqrt(((Y - (x0p @ self.H.T)[:, :, None])**2).sum((1, 2)))
        umin, a, s = hyp_terms(Y - (x1p @ self.H.T)[:, :, None])
        e0 = Y - (x0 @ self.H.T)[:, :, None]
        beta = 0.5 * Y.shape[1] * LAM * np.log(SW2) + 0.5 * (e0**2).sum((1, 2)) / SW2 - 0.5 * umin.sum(1)
        x1, P1, _, _ = self.kf(x1p, P1p, ym - a, (SW2 + s) / LAM)
        self.g = np.maximum(0, self.g + beta)
        z = self.g == 0
        x1[z], P1[z] = x0[z], P0[z]
        self.x0, self.P0, self.x1, self.P1 = x0, P0, x1, P1
        return self.g.copy(), nis, rn, beta


def run(H, rng, b, attack=None, theta=None, T=HOR):
    K, n = H.shape; x0 = rng.normal(0, 0.1, n); x = np.repeat(x0[None], b, 0); f = Kurt(H, b, x0)
    G, NIS, RN, BE = (np.empty((b, T)) for _ in range(4))
    for t in range(T):
        x = x + rng.normal(size=x.shape) * np.sqrt(SV2)
        Y = (x @ H.T)[:, :, None] + rng.normal(size=(b, K, LAM)) * np.sqrt(SW2)
        if attack and t >= T0:
            hit = rng.random((b, K)) < 0.5
            if attack in ("fdi", "hybrid"):
                Y += (hit * rng.uniform(-theta[0], theta[0], (b, K)))[:, :, None]
            if attack in ("jamming", "hybrid"):
                h2 = rng.random((b, K)) < 0.5
                Y += rng.normal(size=Y.shape) * np.sqrt(h2 * rng.uniform(theta[1], 2 * theta[1], (b, K)))[:, :, None]
        G[:, t], NIS[:, t], RN[:, t], BE[:, t] = f.step(Y)
    return G, NIS, RN, BE


ATT = [("fdi", (0.02, 0)), ("fdi", (0.01, 0)), ("fdi", (0.005, 0)), ("jamming", (0, 2e-4)), ("jamming", (0, 5e-5)), ("hybrid", (0.02, 2e-4)), ("hybrid", (0.005, 5e-5))]


def our_stats(nis, mu, sd, m):
    from scipy.stats import chi2
    g = X.cusum(nis, mu, sd); thr = chi2.ppf(0.99, m)
    s = np.clip(0.5 * np.minimum(1, nis / (2 * thr)) + 0.3 * np.minimum(1, g / 10), 0, 1)
    return {"NIS (single cycle)": nis, "CUSUM on NIS": g, "EWMA on NIS": X.ewma(nis), "Leaky accumulator (no timing)": X.leaky(s)}


def np_cusum(rn, mean):
    out, s = np.empty_like(rn), np.zeros(len(rn))
    for t in range(rn.shape[1]):
        s = np.maximum(0, s + rn[:, t] - mean); out[:, t] = s
    return out


def main():
    rows, diag = [], []
    for scale in ("incidence", "susceptance"):
        H = h_matrix(scale); m = 23 * LAM
        for seed in X.SEEDS:
            r = np.random.default_rng([EXP, seed, 0 if scale == "incidence" else 1])
            cal = run(H, r, N_CAL); fa = run(H, r, N_FA)
            mu, sd, rm = cal[1].mean(), cal[1].std(), cal[2].mean()
            def stats(z):
                return {"Kurt et al. generalised CUSUM": z[0], "Kurt et al. non-parametric CUSUM": np_cusum(z[2], rm), **our_stats(z[1], mu, sd, m)}
            sc, sf = stats(cal), stats(fa)
            # threshold: 5 % of benign sequences alarm in cycles T0..HOR (same rule for every detector)
            thr = {k: np.quantile(v[:, T0:].max(1), 0.95, method="higher") for k, v in sc.items()}
            diag.append(dict(H_scaling=scale, seed=seed, benign_mean_beta=cal[3].mean(), benign_nis_over_m=cal[1].mean() / m,
                             benign_median_final_g=np.median(cal[0][:, -1])))
            for att, th in ATT:
                s = stats(run(H, r, N_ATT, att, th))
                for k in s:
                    al = s[k][:, T0:] > thr[k]; det = al.any(1); dl = np.where(det, al.argmax(1), np.nan)
                    pre = (sf[k][:, T0:] > thr[k]).any(1).mean()
                    rows.append(dict(H_scaling=scale, seed=seed, attack=att, fdi_bound=th[0], jamming_variance_low=th[1], detector=k, threshold=thr[k],
                                     n_sequences=N_ATT, detection_probability=det.mean(), median_delay=np.nanmedian(dl) if det.any() else np.nan,
                                     mean_delay_detected=np.nanmean(dl) if det.any() else np.nan, achieved_sequence_fa=pre))
        print(scale, "done", flush=True)
    E = pd.DataFrame(rows); E.to_csv(os.path.join(OUT, "kurt_comparison_per_seed.csv"), index=False, float_format="%.10g")
    k = ["H_scaling", "attack", "fdi_bound", "jamming_variance_low", "detector"]
    E.groupby(k, sort=False).agg(n_sequences=("n_sequences", "sum"), detection_mean=("detection_probability", "mean"), detection_sd=("detection_probability", "std"),
                                 mean_delay=("mean_delay_detected", "mean"), mean_delay_sd=("mean_delay_detected", "std"), achieved_sequence_fa=("achieved_sequence_fa", "mean")
                                 ).reset_index().to_csv(os.path.join(OUT, "kurt_comparison_summary.csv"), index=False, float_format="%.10g")
    pd.DataFrame(diag).to_csv(os.path.join(OUT, "kurt_benign_diagnostics.csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
