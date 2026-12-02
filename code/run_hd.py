"""Rebuild the three HD sections and same-slide P2 histology directly from public files."""
import argparse
import gzip
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix


def summarize(sample, frame, scope, label):
    target, total = int(frame.target.sum()), int(frame.depth.sum())
    positive = int(frame.target.gt(0).sum())
    return dict(sample=sample, scope=scope, label=label, n_bins=len(frame), total_umi=total,
                gene="ACKR3", target_umi=target, positive_bins=positive,
                detection_pct=100*positive/len(frame), pooled_cp10k=10000*target/total)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("geo", "annotation", "out"):
        parser.add_argument("--"+key, required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    groups, whole, domains = [], [], []
    for sample in ("P1CRC", "P2CRC", "P5CRC"):
        path, = args.geo.glob(f"*_{sample}_filtered_feature_bc_matrix.h5")
        prefix = path.name.split("_filtered")[0]
        with h5py.File(path) as h:
            m = h["matrix"]
            target, = np.flatnonzero(m["features/id"].asstr()[:] == "ENSG00000144476")
            assert m["features/name"].asstr()[target] == "ACKR3"
            bars = m["barcodes"].asstr()[:]
            ptr = m["indptr"][:]
            shape = m["shape"][:]
            depth, counts = (np.zeros(len(bars), dtype=np.int64) for _ in range(2))
            for a in range(0, len(bars), 20000):
                b = min(a+20000, len(bars))
                l, r = int(ptr[a]), int(ptr[b])
                mat = csc_matrix((m["data"][l:r], m["indices"][l:r], ptr[a:b+1]-l),shape=(shape[0], b-a))
                depth[a:b] = np.asarray(mat.sum(axis=0, dtype=np.int64)).ravel()
                counts[a:b] = mat[target,:].toarray().ravel()
        frame = pd.DataFrame(dict(target=counts,depth=depth),index=pd.Index(bars,name="barcode"))
        with gzip.open(args.geo/(prefix+"_Metadata.parquet.gz")) as fh:
            meta = pd.read_parquet(fh,columns=["barcode","UnsupervisedL1"]).set_index("barcode")
        with gzip.open(args.geo/(prefix+"_tissue_positions.parquet.gz")) as fh:
            tissue = pd.read_parquet(fh,columns=["barcode","in_tissue"]).set_index("barcode")
        assert frame.index.is_unique and meta.index.is_unique and tissue.index.is_unique
        assert tissue.loc[frame.index,"in_tissue"].eq(1).all()
        frame["group"] = meta.loc[frame.index,"UnsupervisedL1"]
        whole.append(summarize(sample,frame,"whole_section","all_in_tissue"))
        for group in ("Fibroblast","Endothelial","Tumor"):
            groups.append(summarize(sample,frame.loc[frame.group.eq(group)],"source_unsupervised_label",group))
        if sample == "P2CRC":
            lab = pd.read_csv(args.annotation,sep="\t",header=None,names=["barcode","domain"]).set_index("barcode")
            assert lab.index.is_unique and set(lab.index) == set(frame.index) and len(frame) == 545913
            frame["domain"] = lab.loc[frame.index,"domain"]
            for name, part in frame.groupby("domain"):
                row = summarize(sample,part,"histology",name)
                domains.append(dict(domain=name,bins=len(part),total_umi=row["total_umi"],ACKR3=row["target_umi"],
                                    ACKR3_positive_bins=row["positive_bins"],ACKR3_CP10K=row["pooled_cp10k"]))
        print(sample, len(frame), "bins", flush=True)
    for name, rows in [("HD_compartments",groups),("HD_whole_sections",whole),("HD_P2_pathology_regions",domains)]:
        pd.DataFrame(rows).to_csv(args.out/(name+".csv"),index=False)


if __name__ == "__main__":
    main()
