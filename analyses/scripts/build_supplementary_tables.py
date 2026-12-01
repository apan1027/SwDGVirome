"""Build Tables S4–S10 from archived analysis records and the step 04 matrix."""
import argparse
import csv
import json
from functools import reduce
from itertools import groupby
from operator import add
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from shutil import copyfileobj

from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell

SAMPLES = ("BS", "SA", "IA", "DA")
FUNCTIONS = {
    "复制与生物合成": "Replication and biosynthesis",
    "营养与氧化还原": "Nutrient and redox support",
    "其他候选（见描述）": "Other candidate (see description)",
}


def read_records(path):
    with path.open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        return reader.fieldnames, list(reader)


def gene_tables(matrix_file, files):
    with matrix_file.open(newline="") as source:
        rows = list(csv.DictReader(source))
    matrix = {r["gene_symbol"]: {s: float(r[s]) for s in SAMPLES} for r in rows}
    if len(rows) != 64 or len(matrix) != len(rows):
        raise ValueError("Expected the full 64-label step 04 matrix before top-20 selection")

    rank_rows = []
    baseline = {}
    for omit in ("none", *SAMPLES):
        included = [s for s in SAMPLES if s != omit]
        scores = {g: reduce(add, (v[s] for s in included)) for g, v in matrix.items()}
        ordered = sorted(matrix, key=lambda g: (-scores[g], g.casefold()))
        last = None
        for position, gene in enumerate(ordered, 1):
            score = round(scores[gene], 8)
            if score != last:
                rank = position
            last = score
            if omit == "none":
                baseline[gene] = rank
            old, new = baseline[gene] <= 20, rank <= 20
            change = {(True, True): "retained", (True, False): "exited",
                      (False, True): "entered", (False, False): "outside"}[old, new]
            rank_rows.append([gene, scores[gene], rank, new, omit, old, change,
                              *[matrix[gene][s] for s in SAMPLES]])

    _, functional = read_records(files["S8", "function_vs_distribution"])
    _, annotations = read_records(files["S8", "labels"])
    curated = {r["gene_label"]: r for r in functional}
    function_rows = []
    for gene, rank in baseline.items():
        if rank > 20 and gene not in curated:
            continue
        values = matrix[gene]
        descending = sorted(SAMPLES, key=values.get, reverse=True)
        tiers = ["=".join(samples) for _, samples in groupby(descending, key=values.get)]
        matching = [r for r in annotations if r["gene_label"] == gene]
        if gene in curated:
            record = curated[gene]
            category = FUNCTIONS[record["functional_group"]]
            ids, descriptions = record["dbids"], record["descriptions"]
        else:
            category = "Other candidate (see description)"
            ids = "; ".join(r["dbid"] for r in matching)
            descriptions = "; ".join(r["db_desc"] for r in matching)
        total = reduce(add, values.values())
        function_rows.append([gene, *[values[s] for s in ("BS", "DA", "IA", "SA")],
                              rank, rank <= 20, category, ">".join(tiers), tiers[0],
                              100 * values[descending[0]] / float(format(total, ".15g")), ids, descriptions])
    return {"gene_ranks": rank_rows, "function_vs_distribution": function_rows}


def gwvc_spotcheck_rows(path):
    fields = ["reference", "query_id", "target_id", "ani_pct", "query_af_pct",
              "species", "related", "tier"]
    with path.open(newline="", encoding="utf-8") as source:
        rows = [{"reference": "GWVC", "query_id": row["vOTU"],
                 "target_id": row["best_gwvc_hit"], "ani_pct": row["ani"],
                 "query_af_pct": row["af_query"], "species": "True",
                 "related": "True", "tier": "species"}
                for row in csv.DictReader(source) if row["species_level_MIUViG"] == "yes"]
    return fields, rows


def validate_gwvc_spotcheck(rows, hits_file):
    _, hits = read_records(hits_file)
    expected = {(r["query_id"], r["GWVC_target_id"]) for r in hits
                if r["primary"] == "True" and r["GWVC_tier"] == "species"}
    actual = {(r["query_id"], r["target_id"]) for r in rows}
    if len(actual) != len(rows) or actual != expected:
        raise ValueError("S9/species_spotcheck must list each primary GWVC species match exactly once")
    for row in rows:
        if not (row["reference"] == "GWVC" and float(row["ani_pct"]) >= 95
                and float(row["query_af_pct"]) >= 85):
            raise ValueError(f"Invalid GWVC species match for {row['query_id']}")


def append_record(sheet, record):
    cells = []
    for value in record:
        if isinstance(value, float):
            # Explicit numeric text preserves the full stored double on XLSX export.
            cell = WriteOnlyCell(sheet, value=repr(value))
            cell.data_type = "n"
        elif isinstance(value, str):
            cell = WriteOnlyCell(sheet, value=value)
            cell.data_type = "s"
        else:
            cell = value
        cells.append(cell)
    sheet.append(cells)


def hallmark_by_library(source):
    _, controls = read_records(source / "K2-normalized-ratio.tsv")
    _, layers = read_records(source / "K3-viral-vs-nonviral-layer.tsv")
    whole = {row["sample_id"]: row for row in controls}
    by_layer = {(r["sample_id"], r["marker"], r["layer"]): r for r in layers}
    markers = ("integration_excision", "integrase", "ribosomal", "rna_polymerase")
    baseline = {}
    records = []
    for sample in SAMPLES:  # BS is first and supplies each fold-change denominator.
        counts = whole[sample]
        totals = {int(r["mapped_reads"]) for r in layers if r["sample_id"] == sample}
        if len(totals) != 1:
            raise ValueError(f"Inconsistent step 30 mapped-read totals for {sample}")
        mapped = totals.pop()
        signals = [("whole_assembly", m, int(counts[f"{m}_reads"])) for m in markers]
        for label, key in (("integration_excision", "phrog"), ("integrase", "integrase")):
            viral = int(by_layer[sample, key, "viral"]["reads"])
            nonviral = int(by_layer[sample, key, "nonviral"]["reads"])
            if viral + nonviral != int(counts[f"{label}_reads"]):
                raise ValueError(f"Step 30 layer counts disagree for {sample}/{label}")
            signals.append(("viral_contigs", label, viral))
        for layer, marker, reads in signals:
            ppm = reads * 1_000_000 / mapped
            if sample == "BS":
                baseline[layer, marker] = ppm
            ratio = None
            if layer == "whole_assembly" and marker in ("integration_excision", "integrase"):
                ratio = reads / int(counts["ribosomal_reads"])
            records.append([sample, layer, marker, reads, mapped, ppm,
                            ppm / baseline[layer, marker], ratio])
    return records


def build(inputs, matrix, out, upstream=None):
    _, manifest = read_records(inputs / "source-files.tsv")
    files = {}
    for record in manifest:
        table, sheet = record["table"], record["sheet"]
        files[table, sheet] = (upstream / record["upstream_file"] if upstream is not None
                               else inputs / table / f"{sheet}.tsv")
    derived = gene_tables(matrix, files)
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        stage = Path(tmp)
        for n in range(4, 11):
            name = f"S{n}"
            spec = json.loads((inputs / name / "workbook.json").read_text(encoding="utf-8"))
            counts = {r[0]: r[1] for r in spec["readme"] if len(r) >= 2 and isinstance(r[1], int)}
            wb = Workbook(write_only=True)
            readme = wb.create_sheet("README")
            for row in spec["readme"]:
                append_record(readme, row)
            for title, header in spec["columns"].items():
                if (name, title) == ("S6", "hallmark_by_library"):
                    source = (inputs / "S6/upstream" if upstream is None
                              else upstream / "data/30-lysogeny-markers")
                    records = hallmark_by_library(source)
                elif n == 8 and title in derived:
                    records = derived[title]
                else:
                    source_file = files[name, title]
                    if (name, title) == ("S9", "species_spotcheck"):
                        reader = gwvc_spotcheck_rows if upstream is not None else read_records
                        fields, values = reader(source_file)
                        validate_gwvc_spotcheck(values, files["S9", "hits_per_votu"])
                    else:
                        fields, values = read_records(source_file)
                    if (name, title) == ("S7", "shared27"):
                        _, inventory = read_records(files["S6", "inventory"])
                        flagged = {row["vOTU"] for row in inventory}
                        if len(flagged) != 26:
                            raise ValueError("Expected the 26 reference-associated vOTUs from Table S6")
                        for row in values:
                            listed = row["vOTU_id"] in flagged
                            row["reference_associated_ani90_qaf50"] = "Yes" if listed else "No"
                            membership = "among" if listed else "not among"
                            row["reference_evidence_status"] = (
                                f"This vOTU was {membership} the 26 reference-associated vOTUs listed in Table S6."
                            )
                    if name == "S9" and title == "features_per_votu":
                        values = [row for row in values if row["reference"] == "p0057"]
                    if name == "S9" and title in ("gc_by_sample", "codon_usage"):
                        # The manuscript reports descriptive summaries for the sampled libraries.
                        values = [row for row in values if row["row_type"] == "summary"]
                        fields = [field for field in fields if field in header]
                    if n == 8 and title == "pathway_ranks":
                        count_field = "n_samples_detected_TPM_gt_0"
                        fields.append(count_field)
                        for row in values:
                            row[count_field] = sum(float(row[f"tpm_{s}"]) > 0 for s in SAMPLES)
                    if fields != header:
                        raise ValueError(f"{name}/{title}: unexpected input columns")
                    records = [[row[k] if row[k] != "" else None for k in fields] for row in values]
                if counts.get(title) != len(records) or any(len(r) != len(header) for r in records):
                    raise ValueError(f"{name}/{title}: unexpected data dimensions")
                sheet = wb.create_sheet(title)
                append_record(sheet, header)
                for record in records:
                    append_record(sheet, record)
            wb.save(stage / f"Supplemental Table {name}.xlsx")
        for path in sorted(stage.glob("*.xlsx")):
            with NamedTemporaryFile(dir=out, delete=False) as pending:
                pending_path = Path(pending.name)
                try:
                    with path.open("rb") as source:
                        copyfileobj(source, pending)
                    pending.close()
                    pending_path.replace(out / path.name)
                finally:
                    pending_path.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "matrix", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--upstream", type=Path, help="Laboratory analyses directory containing data/ and manuscript/")
    args = parser.parse_args()
    build(args.inputs, args.matrix, args.out, args.upstream)
