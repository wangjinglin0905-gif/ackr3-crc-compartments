"""Numerically cross-check R outputs against GEO rows using independent estimators."""
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = json.loads((ROOT/"input_manifest.json").read_text(encoding="utf-8"))["input_files"]
checked = []
max_errors = {}


def table(file):
    with (ROOT/file).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def assert_close(group, a, b, tolerance=1e-8):
    error = float(np.max(np.abs(np.asarray(a,dtype=float) - np.asarray(b,dtype=float))))
    if not np.isfinite(error) or error > tolerance:
        raise AssertionError((group,error))
    max_errors[group] = max(error,max_errors.get(group,0))


def geo(series):
    annotation = {r["probe"]:r["gene"] for r in table("platform_probe_map.csv")
                  if r["platform"] == ("GPL13158" if series=="GSE39396" else "GPL570")}
    meta, signals, attributes = [], {}, []
    with gzip.open(SOURCE[series]["path"],"rt",encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!Sample_"):
                fields = next(csv.reader([line],delimiter="\t"))
                attributes.append((fields[0],fields[1:]))
            if line.startswith("!series_matrix_table_begin"):
                break
        samples = next(csv.reader([next(handle)],delimiter="\t"))[1:]
        for i,gsm in enumerate(samples):
            item = {"gsm":gsm}
            for key,values in attributes:
                if key == "!Sample_characteristics_ch1":
                    label,value = values[i].split(": ",1)
                    item[label] = value
                elif key in ["!Sample_title","!Sample_description"]:
                    item[key[8:]] = values[i]
            meta.append(item)
        for line in handle:
            probe,_,values = line.partition("\t")
            probe = probe.strip('"')
            if probe in annotation:
                data = np.fromstring(values.strip(),sep="\t")
                assert len(data)==len(samples)
                signals[probe]= np.log2(data) if series=="GSE143985" else data
    return meta,signals,annotation


def stroma(data, annotation, ids):
    parts = []
    for genes in [["COL1A1","COL1A2","DCN","LUM"],["PECAM1","VWF","CDH5","EMCN"]]:
        gs = []
        for gene in genes:
            mat = np.array([v[ids] for k,v in data.items() if annotation[k]==gene])
            standardized = (mat - mat.mean(axis=1,keepdims=True))/mat.std(axis=1,ddof=1,keepdims=True)
            gs.append(np.median(standardized,axis=0))
        parts.append(np.mean(gs,axis=0))
    return np.mean(parts,axis=0)


def ranks(v):
    sorted_ids = np.argsort(v,kind="stable")
    out = np.empty(len(v))
    for value, group in itertools.groupby(enumerate(sorted_ids,1),key=lambda x:v[x[1]]):
        entries = list(group)
        out[[j for _,j in entries]] = sum(i for i,_ in entries)/len(entries)
    return out


def residual(v,z):
    return v - z @ np.linalg.lstsq(z,v,rcond=None)[0]


def cox(x,t,e):
    # Efron tied-risk-set partial likelihood derivatives, independent of R survival.
    x = x - x.mean(axis=0)
    beta = np.zeros(x.shape[1])
    for _ in range(50):
        score = np.zeros(len(beta))
        info = np.zeros((len(beta),len(beta)))
        eta = x@beta
        weights = np.exp(eta-eta.max())
        for time in np.unique(t[e==1]):
            risk,dead = t>=time,(t==time)&(e==1)
            k = int(dead.sum())
            score += x[dead].sum(axis=0)
            w = weights[risk]
            vals = x[risk]
            deadw,deadx = weights[dead],x[dead]
            for j in range(k):
                fraction = j/k
                den = w.sum() - fraction*deadw.sum()
                mean = (w@vals - fraction*(deadw@deadx))/den
                second = (vals.T@(w[:,None]*vals) - fraction*(deadx.T@(deadw[:,None]*deadx)))/den
                score -= mean
                info += second - np.outer(mean,mean)
        step = np.linalg.solve(info,score)
        beta += step
        if abs(step).max() < 1e-11:
            se = np.sqrt(np.linalg.inv(info)[0,0])
            return np.exp([beta[0],beta[0]-1.95996398454005*se,beta[0]+1.95996398454005*se])
    raise ArithmeticError("Cox solution did not converge")


for key, entry in SOURCE.items():
    with Path(entry["path"]).open("rb") as handle:
        assert hashlib.file_digest(handle,"sha256").hexdigest()==entry["sha256"]
checked.append("SHA-256 of all five input files")
m,x,annotation = geo("GSE39396")
for r in table("sorted_contrasts.csv"):
    marker = r["comparison"].split("_")[0]
    groups = {}
    for i,item in enumerate(m):
        groups.setdefault(item["individual"],{})[item["marker"]] = x[r["probe"]][i]
    diffs = np.array([v[marker]-v["Epcam"] for v in groups.values()])
    total = sum(abs(diffs@sg) >= abs(diffs.sum())-1e-12 for sg in itertools.product([-1,1],repeat=len(diffs)))
    assert_close("sorted_means_and_exact_p",[diffs.mean(),total/(2**len(diffs))],
                 [r["mean_log2_diff"],r["p_signflip"]])
assert all(z["expected"]==z["highest"] for z in table("sorted_marker_qc.csv"))
checked.append("Four paired contrasts from GEO, enumeration of 64 signs, and 24 sorting-marker checks")

m,x,annotation = geo("GSE143985")
ids = np.array([i for i,r in enumerate(m) if re.fullmatch(r"ColonCancer \d{3}",r["title"])])
y = ranks(np.array([float(m[i]["budding (p)"]) for i in ids]))
proxy = stroma(x,annotation,ids)
assert_close("budding_proxy",proxy,[r["stroma"] for r in table("budding_patients.csv")])
z = np.column_stack([np.ones(len(ids)),ranks(proxy)])
for r in table("budding_correlations.csv"):
    xr = ranks(x[r["probe"]][ids])
    a,b = (residual(xr,z),residual(y,z)) if r["adjust_proxy"]=="TRUE" else (xr,y)
    assert_close("budding_rho",np.corrcoef(a,b)[0,1],r["rho"])
gindex = {row["gsm"]:i for i,row in enumerate(m)}
for row in table("budding_lcm_pairs.csv"):
    f,c = gindex[row["front_gsm"]],gindex[row["center_gsm"]]
    assert "invasive front" in m[f]["description"] and "tumor center" in m[c]["description"]
    assert m[f]["title"][:15]==m[c]["title"][:15]
    assert_close("LCM_difference",x[row["probe"]][f]-x[row["probe"]][c],row["front_minus_center"])
checked.append("85 distinct whole tumors, two rank correlations plus two partial correlations, six LCM probe pairs")

m,x,annotation = geo("GSE17536")
key = "dfs_event (disease free survival; cancer recurrence)"
ids=np.array([i for i,r in enumerate(m) if r["ajcc_stage"] in ["2","3"] and
              r[key] in ["recurrence","no recurrence"] and float(r["dfs_time"])>0])
eligible = [m[i] for i in ids]
assert [r["gsm"] for r in eligible]==[r["gsm"] for r in table("recurrence_patients.csv")]
t=np.array([float(r["dfs_time"]) for r in eligible])
e=np.array([r[key]=="recurrence" for r in eligible])
age=np.array([float(r["age"]) for r in eligible])
stage=np.array([r["ajcc_stage"]=="3" for r in eligible])
proxy=stroma(x,annotation,ids)
assert len(t)==111 and sum(e)==31
for row in table("recurrence_models.csv"):
    v=x[row["probe"]][ids]
    cols=[(v-v.mean())/v.std(ddof=1)]
    if row["model"]!="crude":
        cols.extend([age,stage])
    if row["model"]=="clinical_stroma":
        cols.append(proxy)
    assert_close("Cox_HR_and_CI",cox(np.column_stack(cols),t,e),[row[k] for k in ["HR","ci_low","ci_high"]])
checked.append("Eligibility, events, stromal proxy and all six Efron Cox HRs / Wald intervals independently recomputed")
report=dict(status="passed",checks=checked,max_absolute_errors=max_errors,numpy=np.__version__)
(ROOT/"independent_QA.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
