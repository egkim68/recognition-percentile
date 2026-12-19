"""Cluster-robust standard errors in the known-truth simulation.
Same design, seeds and draws as script 17 (independent articles, and clusters of 10 articles sharing a random effect
with intraclass correlation 0.05 or 0.10), so the coverage with the plain standard error reproduces script 17 exactly.
The cluster-robust standard error of a journal's RP is sqrt(G / (G - 1) * sum_g (sum_{i in g} (u_i - RP))^2) / N over
its G clusters of 10 articles; it uses no random numbers. The formula (rank_interval) is applied once with each
standard error. Reported per field and arm: coverage of the true rank, coverage at the 5th percentile of journals
(journal-level coverage over replications) and mean interval width (upper minus lower endpoint, in places).
Output: output/cluster_robust_se.csv    Run time: a few minutes."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from common import FIELDS, load_articles
from rp_calculator import rank_interval

REPS = 300
A = load_articles(); rows = []


def draw(rng, mean, var, size):
    var = np.minimum(var, 0.9 * mean * (1 - mean)); k = mean * (1 - mean) / var - 1
    return rng.beta(mean * k, (1 - mean) * k, size)


def cluster_se(u, size=10):
    g = np.arange(len(u)) // size
    G = g.max() + 1
    resid = np.bincount(g, weights=u - u.mean())
    return np.sqrt(G / (G - 1) * np.sum(resid ** 2)) / len(u)


for fi, f in enumerate(FIELDS):
    gr = A[A.field == f].groupby("journal")["u"]; th = gr.mean().to_numpy(); s = gr.std().to_numpy(); N = gr.size().to_numpy(); n = len(th)
    true_rank = rankdata(-th)
    for rho in (0.0, 0.05, 0.10):
        rng = np.random.default_rng(1700 + fi)        # as script 17
        res = {m: dict(cov=[], width=[], jc=np.zeros(n)) for m in ("plain", "cluster_robust")}
        for _ in range(REPS):
            rp = np.empty(n); se = np.empty(n); se_cr = np.empty(n)
            for i in range(n):
                if rho == 0:
                    u = draw(rng, th[i], s[i] ** 2, N[i])
                else:
                    k = int(np.ceil(N[i] / 10)); c = draw(rng, th[i], rho * s[i] ** 2, k)
                    u = draw(rng, np.repeat(c, 10)[:N[i]], (1 - rho) * s[i] ** 2, N[i])
                rp[i] = u.mean(); se[i] = u.std(ddof=1) / np.sqrt(N[i]); se_cr[i] = cluster_se(u)
            rk = rankdata(-rp)
            for m, sev in (("plain", se), ("cluster_robust", se_cr)):
                lo, hi = rank_interval(rp, sev, rk); lo, hi = np.rint(lo), np.rint(hi)
                ok = (true_rank >= lo) & (true_rank <= hi)
                res[m]["cov"].append(ok.mean()); res[m]["width"].append(np.mean(hi - lo)); res[m]["jc"] += ok
        row = dict(field=f, journals=n, cluster_icc=rho, reps=REPS)
        for m in res:
            row[f"coverage_{m}"] = np.mean(res[m]["cov"])
            row[f"p5_journal_coverage_{m}"] = np.quantile(res[m]["jc"] / REPS, 0.05)
            row[f"mean_width_{m}"] = np.mean(res[m]["width"])
        rows.append(row)
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
pd.DataFrame(rows).round(4).to_csv("output/cluster_robust_se.csv", index=False)
