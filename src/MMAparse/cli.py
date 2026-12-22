#!/usr/bin/env python3

import argparse
import csv
import logging
import math
import re
from collections import defaultdict
from pathlib import Path

import yaml


LOG = logging.getLogger("import_longtable")


def is_missing(value):
    text = str(value or "").strip().casefold()
    return text in {"", "na", "nan", "negative", "none"}


def display_gene(value):
    """Apply the legacy -like/~ formatting for display."""
    text = str(value or "").strip()
    text = re.sub(r"-like", "*", text, flags=re.IGNORECASE)
    return text.replace("~", "")


def normalize_gene(value):
    """Normalize for matching only; output retains its display spelling."""
    return re.sub(r"[*~]", "", display_gene(value)).casefold()


def identify_kmeraligner_database(file_name):
    """Extract KmerAligner database identifier from filename."""
    stem = Path(file_name).stem
    prefix = "kmeraligner_"

    if not stem.startswith(prefix):
        return None

    return stem[len(prefix):]


def parse_number(value):
    """Parse numbers such as '99.9', '99.9%', or '99,9'."""
    if is_missing(value):
        return None

    text = str(value).strip().replace("%", "").replace(" ", "")

    # Handle decimal-comma values while retaining common thousands separators.
    if "," in text and "." not in text and text.count(",") == 1:
        text = text.replace(",", ".")
    else:
        text = text.replace(",", "")

    match = re.search(r"-?\d+(?:\.\d+)?", text)
    return float(match.group(0)) if match else None


def parse_ratio_coverage(value):
    """Convert Query / Template length to query/template * 100."""
    if is_missing(value):
        return None

    numbers = re.findall(r"\d+(?:[.,]\d+)?", str(value))
    if len(numbers) < 2:
        return None

    query_length = parse_number(numbers[0])
    template_length = parse_number(numbers[1])

    if query_length is None or not template_length:
        return None

    return 100.0 * query_length / template_length


def read_long_table(path):
    """Pivot the long table into one dict per Sample/Module/File/Row."""
    required = {"Sample", "Module", "File", "Row", "Column", "Value"}
    records = {}

    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                f"Long table is missing required columns: {sorted(missing)}"
            )

        for source in reader:
            sample = source["Sample"].strip()
            module = source["Module"].strip().casefold()
            file_name = source["File"].strip()
            row_id = source["Row"].strip()
            column = source["Column"].strip()
            value = source["Value"].strip()

            if not sample or not module or not column or is_missing(value):
                continue

            key = (sample, module, file_name, row_id)
            record = records.setdefault(
                key,
                {
                    "Sample": sample,
                    "Module": module,
                    "File": file_name,
                },
            )

            if column in record and record[column] != value:
                raise ValueError(
                    f"Conflicting values for {key}, column {column!r}: "
                    f"{record[column]!r} and {value!r}"
                )

            record[column] = value

    return list(records.values())


def load_gene_list(value, config_dir):
    """Load a gene list from a path or from an inline YAML list."""
    if isinstance(value, list):
        genes = value
    else:
        path = Path(value)
        if not path.is_absolute():
            path = config_dir / path
        with path.open(encoding="utf-8") as handle:
            genes = [line.strip() for line in handle]

    return {
        normalize_gene(gene)
        for gene in genes
        if not is_missing(gene)
    }


def metric_values(module, row):
    """Return identity and coverage values for a QC-checked module."""
    if module == "resfinder":
        return (
            [parse_number(row.get("Identity"))],
            [parse_number(row.get("Coverage"))],
        )

    if module in {"plasmidfinder", "virulencefinder"}:
        return (
            [parse_number(row.get("Identity"))],
            [parse_ratio_coverage(row.get("Query / Template length"))],
        )

    if module in {"chtyper", "kmeraligner"}:
        return (
            [
                parse_number(row.get("Template_Identity")),
                parse_number(row.get("Query_Identity")),
            ],
            [
                parse_number(row.get("Template_Coverage")),
                parse_number(row.get("Query_Coverage")),
            ],
        )

    if module == "blastn":
        identity = parse_number(row.get("pident"))
        alignment_length = parse_number(row.get("length"))
        query_length = parse_number(row.get("qlen"))

        coverage = None
        if alignment_length is not None and query_length not in (None, 0):
            coverage = 100.0 * alignment_length / query_length

        return [identity], [coverage]

    return [], []


def passes_qc(module, row, qc_config):
    """
    Return (keep, imperfect).

    For blastn, a hit is discarded only if BOTH identity and coverage are
    below 99.9%. For the other configured modules, either metric below its
    cutoff discards the hit.
    """
    thresholds = qc_config.get(module)
    if not thresholds:
        return True, False

    identities, coverages = metric_values(module, row)

    if not identities or not coverages:
        LOG.warning("Skipping %s row with unavailable QC metrics: %r", module, row)
        return False, False

    if any(value is None for value in identities + coverages):
        LOG.warning("Skipping %s row with missing QC metrics: %r", module, row)
        return False, False

    identity = min(identities)
    coverage = min(coverages)
    min_identity = float(thresholds["identity"])
    min_coverage = float(thresholds["coverage"])

    if module == "blastn":
        if identity < min_identity and coverage < min_coverage:
            return False, False
        return True, False

    if identity < min_identity or coverage < min_coverage:
        return False, False

    imperfect = any(
        not math.isclose(value, 100.0, rel_tol=0.0, abs_tol=1e-9)
        for value in identities + coverages
    )
    return True, imperfect


def classify_resfinder(gene, phenotype, config):
    """Classify one ResFinder gene into one or more resistance categories."""
    gene_key = normalize_gene(gene)

    # Gene-list overrides
    if gene_key in config["amblerc_genes"]:
        return ["amblerc"]

    if gene_key in config["carbapenemase_genes"]:
        return ["carbapenemase"]

    phenotype_key = str(phenotype or "").strip().casefold()

    # First check legacy categorical phenotype values.
    target = config["phenotype_to_column"].get(phenotype_key)

    if target:
        targets = [target]
    else:
        # New ResFinder format: comma-separated antimicrobial substances.
        substances = [
            item.strip().casefold()
            for item in phenotype_key.split(",")
            if item.strip()
        ]

        targets = list(dict.fromkeys(
            config["antimicrobial_to_column"][item]
            for item in substances
            if item in config["antimicrobial_to_column"]
        ))

    if not targets:
        LOG.warning(
            "Unmapped ResFinder phenotype %r for gene %r",
            phenotype,
            gene,
        )
        return []

    # Preserve special cases.
    if any(t in {"aminoglycoside", "quinolone"} for t in targets):
        if "cr" in gene_key:
            return ["fluoroquinoloneaminoglycoside"]

    if "glycopeptide" in targets and "van" in gene_key:
        if gene_key in config["vancomycin_genes"]:
            return ["vancomycin_gene"]
        return ["vancomycin_transposon"]

    if "macrolide" in targets and gene_key in config["macrolide_genes"]:
        return ["macrolide_gene"]

    return targets


def classify_kmeraligner(row, config):
    """Classify a KmerAligner hit according to its source database."""
    database = identify_kmeraligner_database(row.get("File", ""))

    database_config = config["kmeraligner_databases"].get(database)

    if not database_config:
        LOG.warning("Unknown KmerAligner database: %s", database)
        return None, None

    value = str(row.get(database_config["field"], "")).strip()

    # Collapse VanB subtypes (e.g. VanB_1) to major gene (VanB).
    if database == "vancomycin":
        value = re.sub(r"_\d+$", "", value)

    if is_missing(value):
        return None, None

    return database_config["output"], value


def add_value(sample_values, target, value):
    if target and not is_missing(value) and value not in sample_values[target]:
        sample_values[target].append(value)


def read_metadata(path):
    """Read sample-level run/status/MLST fields from a TSV."""
    required = {"Sample", "run_name", "status", "mlst", "mlst2"}
    metadata = {}

    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise ValueError(
                f"Metadata TSV is missing required columns: {sorted(missing)}"
            )

        for source in reader:
            sample = source["Sample"].strip()
            metadata[sample] = {
                field: source[field].strip()
                for field in ("run_name", "status", "mlst", "mlst2")
            }

    return metadata


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Convert a long-table TSV into legacy group import sheets."
        )
    )
    parser.add_argument("--input", required=True, help="Long-table TSV")
    parser.add_argument("--metadata", help="Sample metadata TSV")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--import_config", default="configs/import_columns.yaml")
    parser.add_argument("--group_config", default="configs/group_headers.yaml")
    args = parser.parse_args()

    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )

    import_config_path = Path(args.import_config)
    with import_config_path.open(encoding="utf-8") as handle:
        raw_config = yaml.safe_load(handle)

    config_dir = import_config_path.parent
    config = {
        "amblerc_genes": load_gene_list(
            raw_config["gene_lists"]["amblerc"], config_dir
        ),
        "carbapenemase_genes": load_gene_list(
            raw_config["gene_lists"]["carbapenemase"], config_dir
        ),
        "macrolide_genes": {
            normalize_gene(gene)
            for gene in raw_config.get("macrolide_genes", [])
        },
        "vancomycin_genes": {
            normalize_gene(gene)
            for gene in raw_config.get("vancomycin_genes", [])
        },
        "phenotype_to_column": {
            str(key).strip().casefold(): value
            for key, value in raw_config.get(
                "phenotype_to_column", {}
            ).items()
        },
        "antimicrobial_to_column": {
            str(key).strip().casefold(): value
            for key, value in raw_config.get(
                "antimicrobial_to_column", {}
            ).items()
        },
        "qc": raw_config.get("qc", {}),
        "module_targets": raw_config.get("module_targets", {}),
        "kmeraligner_databases": raw_config.get(
            "kmeraligner_databases", {}
        ),
    }

    with open(args.group_config, encoding="utf-8") as handle:
        group_config = yaml.safe_load(handle)

    metadata = args.metadata

    if metadata is not None:
        metadata = read_metadata(args.metadata)
    
    long_rows = read_long_table(args.input)

    # Preserve sample order from the input table.
    sample_order = list(dict.fromkeys(row["Sample"] for row in long_rows))
    sample_values = defaultdict(lambda: defaultdict(list))

    for row in long_rows:
        sample = row["Sample"]
        module = row["Module"]

        keep, imperfect = passes_qc(module, row, config["qc"])
        if not keep:
            continue

        if module == "resfinder":
            gene = display_gene(row.get("Resistance gene", ""))
            if is_missing(gene):
                continue
            if imperfect and not gene.endswith("*"):
                gene += "*"

            targets = classify_resfinder(
                gene,
                row.get("Phenotype", ""),
                config,
            )

            for target in targets:
                add_value(sample_values[sample], target, gene)
            continue

        if module == "kmeraligner":
            target, value = classify_kmeraligner(row, config)

            if target and value:
                if imperfect and not value.endswith("*"):
                    value += "*"

                add_value(sample_values[sample], target, value)

            continue

        # For example: plasmidfinder -> enterobacteriaceae,
        # chtyper -> chtype.
        target_spec = config["module_targets"].get(module)
        if target_spec:
            value = str(row.get(target_spec["field"], "")).strip()
            if is_missing(value):
                continue
            if imperfect and not value.endswith("*"):
                value += "*"
            add_value(
                sample_values[sample],
                target_spec["output"],
                value,
            )

    by_group = defaultdict(list)

    for sample in sample_order:
        number_match = re.search(r"\d+", sample)
        group_match = re.match(r"^\D+", sample)
        group = group_match.group(0) if group_match else "Others!"

        sample_name = sample
        sample_number = number_match.group(0) if number_match else ""
        run_name = ""
        status = ""
        mlst = ""
        mlst2 = ""

        if metadata is not None:
            sample_meta = metadata.get(sample, {})
            run_name = sample_meta.get("run_name", "")
            status = sample_meta.get("status", "")
            mlst = sample_meta.get("mlst", "")
            mlst2 = sample_meta.get("mlst2", "")

        output_row = {
            "sample_name": sample_name,
            "sample_number": sample_number,
            "run_name": run_name,
            "status": status,
            "mlst": mlst,
            "mlst2": mlst2,
        }

        for target, values in sample_values[sample].items():
            output_row[target] = ", ".join(values)

        by_group[group].append(output_row)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    for group, columns in group_config.items():
        rows = by_group.get(group, [])
        if not rows:
            continue

        output_path = outdir / f"{group}_importsheet.tsv"
        with output_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=columns,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            writer.writeheader()
            for row in rows:
                writer.writerow({
                    column: row.get(column, "")
                    for column in columns
                })

        LOG.info("Wrote %s", output_path)


if __name__ == "__main__":
    main()
