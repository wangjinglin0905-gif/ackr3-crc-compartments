"""Extract tagged GEO samples, annotated probes and source-normalized expression."""
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "sources"
MATRICES = {key: DATA / (key + "_series_matrix.txt.gz") for key in ("GSE39396","GSE143985","GSE17536")}
ANNOT = {key: DATA / (key + ".annot.gz") for key in ("GPL570","GPL13158")}
GENES = set("ACKR3 COL1A1 COL1A2 DCN LUM PECAM1 VWF CDH5 EMCN EPCAM FAP PTPRC".split())


def write_table(name, records, fields):
    with (HERE / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        writer.writerows(records)


def parse_annot(path):
    probes = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("ID\t"):
                header = line.rstrip("\r\n").split("\t")
                break
        for row in csv.DictReader(handle, delimiter="\t", fieldnames=header):
            if row["Gene symbol"] in GENES and (row["Gene ID"] or "").isdigit():
                if row["Gene symbol"] == "ACKR3":
                    assert row["Gene ID"] == "57007"
                probes[row["ID"]] = (row["Gene symbol"], row["Gene ID"])
    assert set(v[0] for v in probes.values()) == GENES
    return probes


def extract(accession, path, maps):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        rows = csv.reader(handle, delimiter="\t")
        attributes, characteristics = {}, []
        for row in rows:
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0] == "!Sample_characteristics_ch1":
                characteristics.append(row[1:])
            elif row[0] in {"!Sample_title","!Sample_geo_accession","!Sample_platform_id",
                            "!Sample_description","!Sample_data_processing"}:
                attributes[row[0][8:]] = row[1:]
        header = next(rows)
        accessions = attributes["geo_accession"]
        assert header[1:] == accessions and len(set(accessions)) == len(accessions)
        platforms = set(attributes["platform_id"])
        assert len(platforms) == 1
        platform = platforms.pop()
        assert platform == ("GPL13158" if accession == "GSE39396" else "GPL570")
        probes = maps[platform]
        meta = []
        for i, gsm in enumerate(accessions):
            rec = dict(gsm=gsm, title=attributes["title"][i], description=attributes.get("description",[""]*len(accessions))[i])
            for field in characteristics:
                key, val = field[i].split(": ", 1)
                if key in rec:
                    raise ValueError(f"Repeated field {key}")
                rec[key] = val
            meta.append(rec)
        fields = list(dict.fromkeys(key for item in meta for key in item))
        write_table(f"{accession}_metadata.csv", meta, fields)
        extracts = []
        total = 0
        for row in rows:
            if row[0] == "!series_matrix_table_end":
                break
            total += 1
            if row[0] not in probes:
                continue
            assert len(row) == len(header)
            values = [float(v) for v in row[1:]]
            if accession == "GSE143985":
                if min(values) <= 0:
                    raise ValueError("Nonpositive target or marker at log2 transform")
                values = [math.log2(v) for v in values]
            assert all(map(math.isfinite, values))
            extracts.append(dict(probe=row[0], gene=probes[row[0]][0], **dict(zip(accessions, values))))
        assert len({r['probe'] for r in extracts}) == len(extracts)
        assert {r["gene"] for r in extracts} == GENES
        write_table(f"{accession}_expression.csv", extracts, ["probe","gene",*accessions])
        return dict(samples=len(meta), features=total, selected_probes=len(extracts), platform=platform,
                    processing=sorted(set(attributes["data_processing"])),
                    scale="log2 of positive MAS5 signal" if accession=="GSE143985" else "published RMA log2")


def main():
    maps = {key: parse_annot(path) for key,path in ANNOT.items()}
    write_table("platform_probe_map.csv",
                [dict(platform=plat,probe=probe,gene=gene,entrez=entrez)
                 for plat,probes in maps.items() for probe,(gene,entrez) in probes.items()],
                ["platform","probe","gene","entrez"])
    manifest = {"input_files":{}, "series":{}}
    for key,path in {**ANNOT,**MATRICES}.items():
        with path.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        manifest["input_files"][key] = dict(path=str(path), sha256=digest, bytes=path.stat().st_size)
    for accession,path in MATRICES.items():
        manifest["series"][accession] = extract(accession,path,maps)
    (HERE/"input_manifest.json").write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding="utf-8")


if __name__ == "__main__":
    main()