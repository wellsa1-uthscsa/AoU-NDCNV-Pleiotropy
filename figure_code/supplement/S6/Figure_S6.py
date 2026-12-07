from pathlib import Path
import hashlib, json, shutil
import numpy as np
import pandas as pd
ROOT = Path(__file__).resolve().parent
I, O = ROOT / "inputs", ROOT / "outputs"
O.mkdir(exist_ok=True)
m = json.loads((I / "source_manifest.json").read_text())
for filename, key in [("direction_model_coefficients.csv", "extract_sha256"), ("approved_original.png", "approved_png_sha256")]:
    assert hashlib.sha256((I / filename).read_bytes()).hexdigest() == m[key]
d = pd.read_csv(I / "direction_model_coefficients.csv")
# Explicit audit rule reproducing the displayed summaries, not a recovered original plotting rule.
num = ["beta", "se", "odds_ratio", "ci_low", "ci_high"]
d["valid"] = (d.status == "ok") & np.isfinite(d[num]).all(axis=1) & (d.se > 0) & (d.ci_low > 0) & (d.ci_high >= d.ci_low) & (d.odds_ratio > 0)
w = d.loc[d.valid].pivot(index="phenotype", columns="model", values="beta").dropna()
w = w.rename(columns={"ND_DEL_vs_none":"beta_DEL", "ND_DUP_vs_none":"beta_DUP"})
w["delta_DEL_minus_DUP"] = w.beta_DEL - w.beta_DUP
r = {"paired_phenotypes":len(w), "DEL_higher":int((w.delta_DEL_minus_DUP>0).sum()), "DUP_higher":int((w.delta_DEL_minus_DUP<0).sum()), "ties":int((w.delta_DEL_minus_DUP==0).sum()), "median_beta_DEL":float(w.beta_DEL.median()), "median_beta_DUP":float(w.beta_DUP.median()), "excluded_phenotypes":sorted(set(d.phenotype)-set(w.index)), "filter":"Both models status ok, finite beta/SE/OR/CI, positive SE/OR/lower CI and ordered CI. Audit rule reproduces approved summary; original exact plotting filter unavailable.", "artwork":"Original approved PNG copied byte-for-byte; no plotting or refitting."}
assert (r["paired_phenotypes"],r["DEL_higher"],r["DUP_higher"],round(r["median_beta_DEL"],3),round(r["median_beta_DUP"],3)) == (60,40,20,.185,.089)
w.to_csv(O / "paired_coefficients.csv")
(O / "Figure_S6_audit.json").write_text(json.dumps(r,indent=2))
shutil.copyfile(I / "approved_original.png", O / "Figure_S6_NDCNV.png")
print(json.dumps(r,indent=2))
