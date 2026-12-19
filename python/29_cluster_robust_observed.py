"""Cluster-robust standard errors for the observed LIS journals.
Volume and issue come from the Scopus records of the LIS articles, matched by DOI to the Crossref records. Articles
without a matched volume and issue form clusters of one. Article percentiles are those of the paper (within year over
the LIS pool, looked up by year and citation count). The cluster-robust standard error of a journal's RP is
sqrt(G / (G - 1) * sum_g (sum_{i in g} (u_i - RP))^2) / N over its G clusters; the design effect is its square divided
by the square of the plain standard error. The formula (rank_interval) is applied with each standard error. One journal
whose duplicate-DOI versions were merged in the data keeps its plain standard error.
The journal key and the Scopus export name journals and are not published; run with
    python python/29_cluster_robust_observed.py journal_key.csv crossref_raw_folder scopus_export.csv
(crossref_raw_folder holds one csv per journal with columns doi, c, year). Outputs, by anonymized code and in aggregate:
output/cluster_robust_observed_lis.csv and output/cluster_robust_observed_lis_journals.csv."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from common import load_articles
from rp_calculator import rank_interval

key, folder, scopus = sys.argv[1:4]
A = load_articles(); a = A[A.field == "LIS"].copy()
lut = a.drop_duplicates(["year", "citations"]).set_index(["year", "citations"])["u"]
k = pd.read_csv(key); lis = k[(k.field == "LIS") & (k.retained == 1)]
frames = []
for _, r in lis.iterrows():
    d = pd.read_csv(f"{folder}/{r.journal}.csv", dtype={"doi": str}); d["code"] = r.code; frames.append(d)
cr = pd.concat(frames)
cr["year"] = pd.to_numeric(cr["year"], errors="coerce"); cr["c"] = pd.to_numeric(cr["c"], errors="coerce")
cr = cr[cr.year.between(2021, 2025)].copy()
counts = cr.groupby("code").size(); repo = a.groupby("journal").size()
same = counts.reindex(repo.index) == repo                       # journals whose records match the paper's article set
cr = cr[cr.code.isin(same[same].index)].copy()
cr["u"] = [lut.get((y, c), np.nan) for y, c in zip(cr.year, cr.c)]
cr["doi"] = cr.doi.str.lower().str.strip()
sc = pd.read_csv(scopus, usecols=["DOI", "Volume", "Issue"], dtype=str, low_memory=False).dropna(subset=["DOI"])
sc["doi"] = sc.DOI.str.lower().str.strip(); sc = sc.drop_duplicates("doi")
m = cr.merge(sc[["doi", "Volume", "Issue"]], on="doi", how="left")
m["has_issue"] = m.Volume.notna() & m.Issue.notna()
m["cl"] = np.where(m.has_issue, m.code + "|" + m.Volume.astype(str) + "|" + m.Issue.astype(str), m.code + "|single|" + m.doi)


def cluster_se(g):
    u = g.u.to_numpy(); r = g.groupby("cl").u.apply(lambda x: (x - u.mean()).sum()).to_numpy(); G = len(r)
    return np.sqrt(G / (G - 1) * np.sum(r ** 2)) / len(u)


gj = a.groupby("journal").u
J = pd.DataFrame({"rp": gj.mean(), "se_plain": gj.std() / np.sqrt(gj.size()), "articles": gj.size()})
J["se_cluster_robust"] = m.groupby("code").apply(cluster_se).reindex(J.index)
J["se_cluster_robust"] = J.se_cluster_robust.fillna(J.se_plain)
J["share_with_issue"] = m.groupby("code").has_issue.mean().reindex(J.index).fillna(0)
J["design_effect"] = (J.se_cluster_robust / J.se_plain) ** 2
n = len(J); rk = rankdata(-J.rp.to_numpy())
lo, hi = (np.rint(x) for x in rank_interval(J.rp.to_numpy(), J.se_plain.to_numpy(), rk))
lc, hc = (np.rint(x) for x in rank_interval(J.rp.to_numpy(), J.se_cluster_robust.to_numpy(), rk))
J["rank"] = rk; J["lower_plain"] = lo; J["upper_plain"] = hi; J["lower_cluster_robust"] = lc; J["upper_cluster_robust"] = hc
w, wc = hi - lo, hc - lc
q = lambda r: 1 + np.floor(4 * (r - 1) / n)
good = J.share_with_issue >= 0.5
out = dict(journals=n, journals_cluster_robust=int(J.index.isin(same[same].index).sum()),
           share_articles_with_issue=m.has_issue.mean(), journals_issue_for_half_or_more=int(good.sum()),
           median_design_effect=J.design_effect.median(), median_design_effect_issue_half_or_more=J.design_effect[good].median(),
           share_design_effect_above_1_9=(J.design_effect > 1.9).mean(), share_design_effect_below_1=(J.design_effect < 1).mean(),
           median_width_plain=np.median(w), median_width_cluster_robust=np.median(wc),
           median_width_ratio=np.median(wc[w > 0] / w[w > 0]), share_widened_25_percent=np.mean((wc - w) / np.maximum(w, 1) >= 0.25),
           quartile_crossing_plain=np.mean(q(lo) != q(hi)), quartile_crossing_cluster_robust=np.mean(q(lc) != q(hc)))
pd.DataFrame([out]).round(4).to_csv("output/cluster_robust_observed_lis.csv", index=False)
J.drop(columns=["rp"]).round(5).to_csv("output/cluster_robust_observed_lis_journals.csv", index_label="code")
print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()})
