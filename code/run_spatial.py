"""Patient-level ACKR3 analysis of the original, pathologist-annotated Visium data."""
import argparse
import hashlib
import io
import itertools
import json
import platform
from pathlib import Path
from zipfile import ZipFile

import h5py
import numpy as np
import pandas as pd
import scipy
from scipy import sparse
from scipy.stats import binomtest, hypergeom

TARGET = "ENSG00000144476"
EPITHELIAL = ["EPCAM", "KRT8", "KRT18", "KRT19"]
STROMAL = ["COL1A1", "COL1A2", "COL3A1", "DCN"]
SEED = 20261121
LOW_QUALITY_SECTION = "SN124_A551763_Rep2"


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def pinned_input(directory, manifest, name):
    path = directory / name
    receipt = manifest.loc[name]
    digest = sha256(path)
    assert digest == receipt.sha256 and path.stat().st_size == receipt.bytes, name
    return path, {"file": name, "bytes": int(receipt.bytes), "sha256": digest,
                  "previous_official_md5": receipt.official_md5}


def section_spots(path, section, annotation_archive, mapping, figure_out):
    sources = [n for n in annotation_archive.namelist() if n.endswith(f"_{section}.csv")]
    assert len(sources) == 1, section
    with annotation_archive.open(sources[0]) as fh:
        labels = pd.read_csv(fh, keep_default_na=False).set_index("Barcode")
    assert labels.index.is_unique and len(labels.columns) == 1, section
    assert labels.columns[0] in {"Pathologist Annotations", "Pathologist Annotation",
                                 "Pathologist annotation", "Pathologist_KH"}, section
    with ZipFile(path) as archive:
        positions = pd.read_csv(archive.open(f"{section}/spatial/tissue_positions_list.csv"), header=None,
                                names=["barcode","in_tissue","grid_r","grid_c","px_r","px_c"]).set_index("barcode")
        scale = json.loads(archive.read(f"{section}/spatial/scalefactors_json.json"))
        if figure_out is not None:
            (figure_out / "selected_he.png").write_bytes(archive.read(f"{section}/spatial/tissue_hires_image.png"))
            (figure_out / "selected_scale.json").write_text(json.dumps(dict(section=section, **scale), indent=2))
        data = archive.read(f"{section}/filtered_feature_bc_matrix.h5")
    with h5py.File(io.BytesIO(data), "r") as handle:
        matrix = handle["matrix"]
        ids = matrix["features/id"].asstr()[:]
        names = matrix["features/name"].asstr()[:]
        types = matrix["features/feature_type"].asstr()[:]
        barcodes = matrix["barcodes"].asstr()[:]
        count = matrix["data"][:]
        idx = matrix["indices"][:]
        ptr = matrix["indptr"][:]
        shape = tuple(matrix["shape"][:])
    assert set(types) == {"Gene Expression"}
    assert (count >= 0).all() and np.issubdtype(count.dtype, np.integer)
    assert len(set(barcodes)) == len(barcodes) and len(set(labels.index)) == len(barcodes)
    assert set(barcodes) == set(labels.index) and positions.index.is_unique
    p = positions.loc[barcodes, ["in_tissue","px_r","px_c"]].copy()
    p["original_label"] = labels.loc[barcodes].iloc[:, 0]
    p["coarse_label"] = p.original_label.map(mapping)
    assert p.coarse_label.notna().all()
    p["x_hires"] = p.px_c * scale["tissue_hires_scalef"]
    p["y_hires"] = p.px_r * scale["tissue_hires_scalef"]
    target = np.flatnonzero(ids == TARGET)
    assert len(target) == 1 and names[target[0]] in {"ACKR3", "CXCR7"}, section
    matrix = sparse.csc_matrix((count, idx, ptr), shape=shape)
    p["umi"] = np.asarray(matrix.sum(axis=0, dtype=np.int64)).ravel()
    p["ACKR3"] = matrix[target, :].toarray().ravel()
    # Check target extraction against original 10x CSC buffers by column.
    direct = np.bincount(np.searchsorted(ptr[1:], np.flatnonzero(idx == target[0]), side="right"),
                         weights=count[idx == target[0]], minlength=len(barcodes))
    assert np.array_equal(direct, p.ACKR3), section
    assert (p.ACKR3 <= p.umi).all()
    keep = (p.in_tissue == 1) & (p.umi >= 500) & ~p.coarse_label.isin(["author_exclude", "unlabelled"])
    if figure_out is not None:
        p["in_primary_region"] = keep & p.coarse_label.isin(["stroma","tumor"])
        p.to_csv(figure_out / "selected_spots.csv", index_label="barcode")
    idx_keep = np.flatnonzero(keep)
    for name, genes in (("epithelial_markers", EPITHELIAL), ("stromal_markers", STROMAL)):
        markers = [np.flatnonzero(names == gene) for gene in genes]
        assert all(len(marker) == 1 for marker in markers), (section, name)
        p[name] = np.asarray(matrix[np.concatenate(markers), :].sum(axis=0, dtype=np.int64)).ravel()
    p = p.iloc[idx_keep].copy()
    p["expected_positive_500"] = hypergeom.sf(0, p.umi, p.ACKR3, 500)
    assert p.expected_positive_500.between(0, 1).all()
    assert (p.loc[p.ACKR3 == 0, "expected_positive_500"] == 0).all()
    return p


def group_stats(spots):
    totals = int(spots.umi.sum())
    count = int(spots.ACKR3.sum())
    n = len(spots)
    return {
        "n_spots": n, "total_umi": totals, "target_umi": count,
        "positive_spots": int((spots.ACKR3 > 0).sum()),
        "ackr3_cp10k": 10000 * count / totals if totals else np.nan,
        "observed_pct": 100 * (spots.ACKR3 > 0).mean() if n else np.nan,
        "expected_pct_500": 100 * spots.expected_positive_500.mean() if n else np.nan,
        "epithelial_markers_cp10k": 10000 * spots.epithelial_markers.sum() / totals if totals else np.nan,
        "stromal_markers_cp10k": 10000 * spots.stromal_markers.sum() / totals if totals else np.nan,
    }


def make_section_tables(meta, spots):
    depths = spots[spots.umi >= 1000]
    fibro = spots.original_label.str.replace("_", " ").isin(
        ["stroma fibroblastic IC low", "stroma fibroblastic IC med"]
    )
    selections = {
        "main": (spots[spots.coarse_label == "tumor"], spots[spots.coarse_label == "stroma"]),
        "min_1000": (depths[depths.coarse_label == "tumor"], depths[depths.coarse_label == "stroma"]),
        "fibroblastic_low_med": (spots[spots.coarse_label == "tumor"], spots[fibro]),
    }
    effects, groups = [], []
    for sensitivity, (tumor, stroma) in selections.items():
        a, b = group_stats(tumor), group_stats(stroma)
        eligible = min(a["n_spots"], b["n_spots"]) >= 30
        base = dict(meta, analysis=sensitivity, eligible=eligible)
        for label, values in (("tumor", a), ("stroma", b)):
            groups.append(dict(base, compartment=label, **values))
        cols = ("ackr3_cp10k", "observed_pct", "expected_pct_500",
                "epithelial_markers_cp10k", "stromal_markers_cp10k")
        effects.append(dict(base, **{c: b[c] - a[c] if eligible else np.nan for c in cols}))
    return effects, groups


def mean_summary(values, primary):
    n = len(values)
    if not n:
        return {"n_patients": 0}
    mean = values.mean()
    positive = int(np.sum(values > 0))
    negative = int(np.sum(values < 0))
    boot_rows = np.random.default_rng(SEED).integers(n, size=(50000, n))
    lo, hi = np.quantile(values[boot_rows].mean(axis=1), [0.025, 0.975])
    leave_one_out = (values.sum() - values) / (n - 1) if n > 1 else [np.nan]
    out = dict(n_patients=n, mean=mean, ci_low=lo, ci_high=hi, positive=positive, negative=negative,
               zero=n-positive-negative, loo_min=np.min(leave_one_out), loo_max=np.max(leave_one_out))
    if primary:
        signs = np.asarray(list(itertools.product([-1, 1], repeat=n)))
        null = np.abs((signs * values).mean(axis=1))
        out["exact_signflip_p"] = float((null >= abs(mean) - 1e-12).mean())
        out["exact_sign_p"] = (binomtest(positive, positive+negative).pvalue
                               if positive + negative else 1.0)
    return out


def summarize(effects):
    frames = {}
    for analysis, frame in effects[effects.eligible].groupby("analysis"):
        frames[analysis] = frame
    main = frames["main"]
    frames["omit_source_low_quality"] = main[main["section"] != LOW_QUALITY_SECTION]
    complete = main.groupby("patient")["section"].transform("size") == 2
    frames["both_sections_available"] = main[complete]
    columns = ["ackr3_cp10k", "observed_pct", "expected_pct_500", "epithelial_markers_cp10k",
               "stromal_markers_cp10k"]
    patient_tables, summaries = [], []
    for analysis, frame in frames.items():
        grouped = frame.groupby("patient")
        patients = grouped[columns].mean().join(grouped.size().rename("n_sections")).reset_index()
        patients.insert(0, "analysis", analysis)
        patient_tables.append(patients)
        for metric in columns:
            primary = analysis == "main" and metric == "ackr3_cp10k"
            summaries.append({"analysis": analysis, "measure": metric,
                              **mean_summary(patients[metric].to_numpy(), primary)})
    return pd.concat(patient_tables, ignore_index=True), pd.DataFrame(summaries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["input", "out"]:
        parser.add_argument("--"+key, required=True, type=Path)
    args = parser.parse_args()
    args.gate = Path(__file__).resolve().parents[1] / "S2_Data"
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(args.gate / "verified_input_manifest.csv").set_index("filename")
    samples = pd.read_csv(args.gate / "sample_gate.csv").sort_values("sample")
    mapping = pd.read_csv(args.gate / "label_mapping_frozen.csv", keep_default_na=False).set_index(
        "original_label").coarse_label
    assert mapping.index.is_unique
    assert len(samples) == 14 and samples.patient.nunique() == 7
    assert samples.groupby("patient").size().eq(2).all()
    annotation, receipt = pinned_input(args.input, manifest, "Pathology_SpotAnnotations.zip")
    receipts = [receipt]
    groups, effects = [], []
    with ZipFile(annotation) as archive:
        for sample in samples.itertuples(index=False):
            name = sample.sample
            path, receipt = pinned_input(args.input, manifest, name + ".zip")
            receipts.append(receipt)
            spots = section_spots(path, name, archive, mapping, out if name == samples.loc[samples.comparison_eligible, "sample"].iloc[0] else None)
            meta = {"section": name, "patient": sample.patient, "source_label": sample.source_patient_label}
            a, b = make_section_tables(meta, spots)
            assert a[0]["eligible"] == sample.comparison_eligible, name
            effects.extend(a)
            groups.extend(b)
            print(f"{name} verified and summarized ({len(spots)} QC spots)", flush=True)
    sections = pd.DataFrame(effects)
    patients, summary = summarize(sections)
    pd.DataFrame(groups).to_csv(out / "visium_section_compartments.csv", index=False)
    sections.to_csv(out / "visium_section_effects.csv", index=False)
    patients.to_csv(out / "visium_patient_effects.csv", index=False)
    summary.to_csv(out / "visium_summary.csv", index=False)
    (out / "raw_input_checks.json").write_text(json.dumps({"inputs": receipts, "seed": SEED}, indent=2))

if __name__ == "__main__":
    main()

