#!/usr/bin/env python3
"""
Collect NIPT QC metrics using the same source fields and calculation order as
wgs_nipt_plot_v6.rmd.

Required input files:
  *.bwa-b37-filtered-idxstats.txt
  *.seqff.txt
  *.wisecondor-bowtie2_b37_cwz.csv
  *.wisecondor-bowtie2_b37-report.txt
  *.wisecondorx-b37_statistics.txt

Output:
  One-row CSV or TSV.

Notes on matching the R Markdown:
- Total reads is the integer sum of Reads mapped and Reads unmapped.
- Fetal fraction is the first SeqFF value multiplied by 100.
- chrY ratio is chrY mapped reads / chr1 mapped reads.
- chrX logR is chromosome X ratio.median and is written with 8 decimal places.
- chrY ratio is written with 8 decimal places.
- chr13/18/21 Z scores come from rows 13, 18 and 21 of the WISECONDOR CWZ file
  and are written with 4 decimal places.
- Gender uses the exact thresholds and decision order in wgs_nipt_plot_v6.rmd.
- Mapped %, Duplicates %, and Low Quality % all use Total reads as the denominator.
- Variant calls (all) counts test-result rows with mbsize > 0.1 Mb.
- Variant calls (QC filtered) additionally requires mbsize >= 10 Mb and abs(Z-score) >= 10.
- Mapped %, Duplicates %, Low Quality %, and Fetal fraction % are written as x100 numeric values with 4 decimal places and no percent sign.
- Mapped % is calculated from the raw mapped and unmapped counts:
    mapped_raw / (mapped_raw + unmapped_raw) * 100
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional


def r_round(value: float, digits: int = 0) -> float:
    """
    Approximate R's round() for ordinary non-halfway values encountered here.
    The input metrics are not expected to land exactly on a binary tie.
    """
    return round(value, digits)


def require_file(path: Path, label: str) -> Path:
    if not path.is_file():
        raise FileNotFoundError(f"{label} file not found: {path}")
    return path


def parse_wisecondor_report(path: Path) -> Dict[str, float]:
    text = path.read_text(encoding="utf-8", errors="replace")

    patterns = {
        "mapped_raw": r"(?m)^\s*Reads mapped:\s*([0-9]+)\s*$",
        "unmapped_raw": r"(?m)^\s*Reads unmapped:\s*([0-9]+)\s*$",
        "duplicates_raw": r"(?m)^\s*Reads rmdup:\s*([0-9]+)\s*$",
        "lowqual_raw": r"(?m)^\s*Reads lowqual:\s*([0-9]+)\s*$",
        "avg_std_dev": r"(?m)^\s*AvgStdDev:\s*([-+0-9.eE]+)\s*%\s*$",
        "avg_all_std_dev": r"(?m)^\s*AvgAllStdDev:\s*([-+0-9.eE]+)\s*%\s*$",
    }

    values: Dict[str, float] = {}
    for key, pattern in patterns.items():
        match = re.search(pattern, text)
        if not match:
            raise ValueError(f"Could not find {key!r} in {path}")
        values[key] = float(match.group(1))

    return values


def parse_variant_call_counts(path: Path) -> Dict[str, int]:
    """
    Reproduce the variant-call counts in wgs_nipt_plot_v6.rmd.

    The R Markdown reads the table below "# Test results: #" with columns:
        z-score, effect, mbsize, location

    It then:
      1. keeps calls with Size (mbsize) > 0.1
      2. Variant calls (all) = number of retained rows
      3. Variant calls (QC filtered) = retained rows where
             Size >= 10 Mb AND abs(Zscore) >= 10
    """
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()

    header_index = None
    for index, line in enumerate(lines):
        fields = re.split(r"\s+", line.strip())
        normalized = [field.lower() for field in fields]
        if normalized[:4] == ["z-score", "effect", "mbsize", "location"]:
            header_index = index
            break

    if header_index is None:
        # Match R's behavior for a report with no parsed test-result rows.
        return {
            "variant_calls_all": 0,
            "variant_calls_qc_filtered": 0,
        }

    all_calls = 0
    qc_filtered_calls = 0

    for line in lines[header_index + 1:]:
        stripped = line.strip()
        if not stripped:
            continue

        fields = re.split(r"\s+", stripped, maxsplit=3)
        if len(fields) < 4:
            continue

        try:
            zscore = float(fields[0])
            # Effect is parsed for structural validation, although it is not
            # part of either count.
            float(fields[1])
            size_mb = float(fields[2])
        except ValueError:
            # Stop/skip safely when later non-table content is encountered.
            continue

        # Same initial filter as:
        # wisecondor_call_list[wisecondor_call_list$Size > 0.1,]
        if size_mb > 0.1:
            all_calls += 1

            # Same QC filter as:
            # Size >= 10 & abs(Zscore) >= 10
            if size_mb >= 10 and abs(zscore) >= 10:
                qc_filtered_calls += 1

    return {
        "variant_calls_all": all_calls,
        "variant_calls_qc_filtered": qc_filtered_calls,
    }


def parse_seqff(path: Path) -> float:
    """
    Reproduces:
        seqff <- read.table(seqff_file, sep=",", header=T)
        seqff_fetal_fraction <- seqff[1,2] * 100
    """
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        rows = list(csv.reader(handle))

    if len(rows) < 2 or len(rows[1]) < 2:
        raise ValueError(f"SeqFF file does not contain a first data row with two columns: {path}")

    try:
        return float(rows[1][1]) * 100.0
    except ValueError as exc:
        raise ValueError(f"Cannot parse the first SeqFF value in {path}: {rows[1][1]!r}") from exc


def parse_idxstats(path: Path) -> Dict[str, int]:
    """
    The R Markdown reads only the first 25 rows and uses column 3 for chr1 and chrY.
    """
    counts: Dict[str, int] = {}

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for row_number, line in enumerate(handle, start=1):
            if row_number > 25:
                break
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                continue
            chrom = fields[0].removeprefix("chr")
            try:
                counts[chrom] = int(fields[2])
            except ValueError:
                continue

    for chrom in ("1", "Y"):
        if chrom not in counts:
            raise ValueError(f"Chromosome {chrom} not found in the first 25 rows of {path}")

    return counts


def parse_wisecondorx_statistics(path: Path) -> float:
    """
    Reproduces chromosome X ratio.median extraction from the first 23 data rows.
    """
    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"chr", "ratio.median"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(
                f"Expected tab-separated columns {sorted(required)} in {path}; "
                f"found {reader.fieldnames}"
            )

        for index, row in enumerate(reader, start=1):
            if index > 23:
                break
            chrom = str(row["chr"]).removeprefix("chr")
            if chrom == "X":
                return float(row["ratio.median"])

    raise ValueError(f"Chromosome X was not found among the first 23 rows of {path}")


def parse_cwz(path: Path) -> Dict[str, float]:
    """
    The R Markdown reads the first CSV column, transposes it, and names the
    22 entries Chr1 ... Chr22.
    """
    values: List[float] = []

    with path.open("r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        for row in csv.reader(handle):
            if not row or not row[0].strip():
                continue
            try:
                values.append(float(row[0].strip()))
            except ValueError as exc:
                raise ValueError(f"Non-numeric CWZ value in {path}: {row[0]!r}") from exc

    if len(values) < 22:
        raise ValueError(f"Expected at least 22 CWZ values in {path}; found {len(values)}")

    return {
        "chr13_z_score": values[12],
        "chr18_z_score": values[17],
        "chr21_z_score": values[20],
    }


def classify_gender(fetal_fraction_pct: float, chr_y_ratio: float, chr_x_logr: float) -> str:
    """
    Exact cutoff values and if/else order from wgs_nipt_plot_v6.rmd.
    """
    chr_x_cutoff_max = 0.016
    chr_x_cutoff_min = -0.016
    chr_y_cutoff = 0.0008
    chr_y_cutoff_max = (0.058 * fetal_fraction_pct / 100.0) + 0.002

    if chr_y_ratio > chr_y_cutoff_max:
        return "XYY"
    if (
        chr_y_ratio < chr_y_cutoff
        and chr_x_logr > chr_x_cutoff_min
        and chr_x_logr < chr_x_cutoff_max
    ):
        return "XX"
    if chr_y_ratio >= chr_y_cutoff and chr_x_logr <= chr_x_cutoff_min:
        return "XY"
    if chr_y_ratio < chr_y_cutoff and chr_x_logr <= chr_x_cutoff_min:
        return "X0"
    if chr_y_ratio < chr_y_cutoff and chr_x_logr >= chr_x_cutoff_max:
        return "XXX"
    if (
        chr_y_ratio >= chr_y_cutoff
        and chr_x_logr > chr_x_cutoff_min
        and chr_x_logr < chr_x_cutoff_max
    ):
        return "XXY"
    if chr_y_ratio >= chr_y_cutoff and chr_x_logr >= chr_x_cutoff_max:
        return "XXXY"
    return "Unknown"


def infer_sample_id(*paths: Path) -> str:
    suffixes = (
        ".bwa-b37-filtered-idxstats.txt",
        ".seqff.txt",
        ".wisecondor-bowtie2_b37_cwz.csv",
        ".wisecondor-bowtie2_b37-report.txt",
        ".wisecondorx-b37_statistics.txt",
    )
    name = paths[0].name
    for suffix in suffixes:
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return paths[0].stem


def collect_metrics(
    idxstats_path: Path,
    seqff_path: Path,
    cwz_path: Path,
    report_path: Path,
    statistics_path: Path,
    sample_id: Optional[str] = None,
) -> Dict[str, object]:
    report = parse_wisecondor_report(report_path)
    variant_counts = parse_variant_call_counts(report_path)
    fetal_fraction = parse_seqff(seqff_path)
    idxstats = parse_idxstats(idxstats_path)
    chr_x_logr = parse_wisecondorx_statistics(statistics_path)
    zscores = parse_cwz(cwz_path)

    mapped_raw = int(report["mapped_raw"])
    unmapped_raw = int(report["unmapped_raw"])
    duplicates_raw = int(report["duplicates_raw"])
    lowqual_raw = int(report["lowqual_raw"])

    total_raw = mapped_raw + unmapped_raw
    if total_raw <= 0 or mapped_raw <= 0 or idxstats["1"] <= 0:
        raise ValueError("Read-count denominator is zero or negative")

    # Read metrics are calculated directly from the raw counts in
    # wisecondor-bowtie2_b37-report.txt.
    #
    # Total reads   = Reads mapped + Reads unmapped
    # Mapped %      = Reads mapped / Total reads
    # Duplicates %  = Reads rmdup / Total reads
    # Low Quality % = Reads lowqual / Total reads
    mapped_pct = mapped_raw / total_raw * 100.0
    duplicates_pct = duplicates_raw / total_raw * 100.0
    low_quality_pct = lowqual_raw / total_raw * 100.0

    chr_y_ratio = idxstats["Y"] / idxstats["1"]
    gender = classify_gender(fetal_fraction, chr_y_ratio, chr_x_logr)

    return {
        "Sample ID": sample_id
        or infer_sample_id(idxstats_path, seqff_path, cwz_path, report_path, statistics_path),
        "Total reads": total_raw,
        "Mapped %": f"{mapped_pct:.4f}",
        "Duplicates %": f"{duplicates_pct:.4f}",
        "Low Quality %": f"{low_quality_pct:.4f}",
        "Fetal fraction %": f"{r_round(fetal_fraction,4):.4f}",
        "Gender": gender,
        # Store these as fixed-width strings so the CSV/TSV always displays
        # exactly 8 and 4 digits after the decimal point, respectively.
        "chrX logR": f"{chr_x_logr:.8f}",
        "chrY ratio": f"{chr_y_ratio:.8f}",
        "chr13 Z score": f"{zscores['chr13_z_score']:.4f}",
        "chr18 Z score": f"{zscores['chr18_z_score']:.4f}",
        "chr21 Z score": f"{zscores['chr21_z_score']:.4f}",
        "Avg Std Dev %": report["avg_std_dev"],
        "Avg All Std Dev %": report["avg_all_std_dev"],
        "Variant calls (all)": variant_counts["variant_calls_all"],
        "Variant calls (QC filtered)": variant_counts["variant_calls_qc_filtered"],
    }


def find_one(directory: Path, pattern: str, label: str) -> Path:
    matches = sorted(directory.glob(pattern))
    if not matches:
        raise FileNotFoundError(f"No {label} file matching {pattern!r} in {directory}")
    if len(matches) > 1:
        joined = "\n  ".join(str(p) for p in matches)
        raise ValueError(
            f"Multiple {label} files match {pattern!r}. Use explicit file arguments:\n  {joined}"
        )
    return matches[0]


def write_result(result: Dict[str, object], output: Optional[Path], delimiter: str) -> None:
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        handle = output.open("w", encoding="utf-8", newline="")
        close_handle = True
    else:
        handle = sys.stdout
        close_handle = False

    try:
        writer = csv.DictWriter(handle, fieldnames=list(result.keys()), delimiter=delimiter)
        writer.writeheader()
        writer.writerow(result)
    finally:
        if close_handle:
            handle.close()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Collect NIPT QC metrics using wgs_nipt_plot_v6.rmd calculations."
    )

    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument(
        "--directory",
        type=Path,
        help="Directory containing one complete sample file set.",
    )
    source.add_argument(
        "--idxstats",
        type=Path,
        help="Path to *.bwa-b37-filtered-idxstats.txt; use with the other explicit paths.",
    )

    parser.add_argument("--seqff", type=Path)
    parser.add_argument("--cwz", type=Path)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--statistics", type=Path)
    parser.add_argument(
        "--prefix",
        help="Sample filename prefix when using --directory. Recommended if the directory contains multiple samples.",
    )
    parser.add_argument("--sample-id", help="Optional Sample ID written to the output.")
    parser.add_argument("-o", "--output", type=Path, help="Output CSV/TSV path; default is stdout.")
    parser.add_argument(
        "--format",
        choices=("csv", "tsv"),
        default="csv",
        help="Output format (default: csv).",
    )
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    try:
        if args.directory:
            directory = args.directory
            if not directory.is_dir():
                raise NotADirectoryError(f"Not a directory: {directory}")

            prefix = args.prefix or "*"
            idxstats = find_one(
                directory, f"{prefix}.bwa-b37-filtered-idxstats.txt", "idxstats"
            )
            seqff = find_one(directory, f"{prefix}.seqff.txt", "SeqFF")
            cwz = find_one(
                directory, f"{prefix}.wisecondor-bowtie2_b37_cwz.csv", "CWZ"
            )
            report = find_one(
                directory, f"{prefix}.wisecondor-bowtie2_b37-report.txt", "WISECONDOR report"
            )
            statistics = find_one(
                directory, f"{prefix}.wisecondorx-b37_statistics.txt", "WISECONDORX statistics"
            )
        else:
            missing = [
                flag
                for flag, value in (
                    ("--seqff", args.seqff),
                    ("--cwz", args.cwz),
                    ("--report", args.report),
                    ("--statistics", args.statistics),
                )
                if value is None
            ]
            if missing:
                parser.error(
                    "When using --idxstats, these arguments are also required: "
                    + ", ".join(missing)
                )

            idxstats = require_file(args.idxstats, "idxstats")
            seqff = require_file(args.seqff, "SeqFF")
            cwz = require_file(args.cwz, "CWZ")
            report = require_file(args.report, "WISECONDOR report")
            statistics = require_file(args.statistics, "WISECONDORX statistics")

        result = collect_metrics(
            idxstats_path=idxstats,
            seqff_path=seqff,
            cwz_path=cwz,
            report_path=report,
            statistics_path=statistics,
            sample_id=args.sample_id,
        )
        write_result(
            result,
            args.output,
            delimiter="," if args.format == "csv" else "\t",
        )
        return 0

    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

