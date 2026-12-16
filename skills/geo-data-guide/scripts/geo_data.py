#!/usr/bin/env python3
"""GEO file links, phenotype extraction and explicit sample matching (stdlib only)."""
from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import re
import sys
import tarfile
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from html.parser import HTMLParser
from pathlib import Path

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series"
MAX_METADATA = 16 * 1024 * 1024
IDENTITY_FIELDS = ("geo_accession", "title", "sample", "sample_id", "sample_name",
                   "subject_id", "patient_id", "individual")


def accession(value):
    match = re.fullmatch(r"GSE([1-9][0-9]*)", value.strip().upper())
    if not match:
        raise ValueError("Expected a GEO series accession, e.g. GSE152418")
    return "GSE" + match.group(1)


def series_url(gse):
    gse = accession(gse)
    digits = gse[3:]
    bucket = "GSE" + (digits[:-3] if len(digits) > 3 else "") + "nnn"
    return f"{BASE}/{bucket}/{gse}/"


def key_name(value):
    return re.sub(r"[^\w]+", "_", value.strip().lower()).strip("_")


def add_field(record, key, value):
    key = key_name(key)
    value = value.strip()
    if not key or not value:
        return
    if key in record and record[key] != value:
        suffix = 2
        while f"{key}__{suffix}" in record:
            suffix += 1
        key = f"{key}__{suffix}"
    record[key] = value


def add_sample_field(record, tag, value):
    tag = re.sub(r"^!Sample_", "", tag)
    if tag.startswith("characteristics_ch"):
        if ":" in value:
            field, val = value.split(":", 1)
            add_field(record, field, val)
        else:
            add_field(record, tag, value)
    else:
        add_field(record, tag, value)


def parse_matrix(lines, source):
    rows, info = [], defaultdict(list)
    for line in lines:
        line = line.rstrip("\r\n")
        if line.startswith("!series_matrix_table_begin"):
            break
        if not line.startswith(("!Sample_", "!Series_")):
            continue
        fields = next(csv.reader([line], delimiter="\t"))
        if fields[0].startswith("!Series_"):
            info[fields[0][8:]].extend(fields[1:])
        else:
            rows.append((fields[0], fields[1:]))
    ids = next((values for tag, values in rows if tag == "!Sample_geo_accession"), [])
    if len(set(ids)) != len(ids) or any(not x for x in ids):
        raise ValueError("Duplicate or empty GEO sample IDs in series matrix")
    samples = [{"geo_accession": x, "metadata_source": source} for x in ids]
    for tag, values in rows:
        if len(values) != len(samples):
            raise ValueError(f"{tag}: {len(values)} values for {len(samples)} samples")
        for sample, value in zip(samples, values):
            add_sample_field(sample, tag, value)
    return samples, dict(info)


def parse_soft(lines, source):
    samples, info, current = [], defaultdict(list), None
    for line in lines:
        line = line.rstrip("\r\n")
        if line.startswith("^"):
            current = None
            if line.startswith("^SAMPLE"):
                current = {"geo_accession": line.split("=", 1)[1].strip(),
                           "metadata_source": source}
                samples.append(current)
        elif current is not None and line.startswith("!Sample_") and "=" in line:
            tag, value = line.split("=", 1)
            add_sample_field(current, tag.strip(), value.strip())
        elif line.startswith("!Series_") and "=" in line:
            tag, value = line.split("=", 1)
            info[tag.strip()[8:]].append(value.strip())
    return samples, dict(info)


def parse_miniml(stream, source):
    root = ET.parse(stream).getroot()
    samples, info = [], defaultdict(list)
    for element in root.iter():
        kind = element.tag.rsplit("}", 1)[-1]
        if kind == "Series":
            for child in element:
                tag = child.tag.rsplit("}", 1)[-1]
                if tag in ("Title", "Type", "Summary") and child.text:
                    info[tag.lower()].append(child.text.strip())
        if kind != "Sample":
            continue
        record = {"metadata_source": source}
        for child in element:
            tag = child.tag.rsplit("}", 1)[-1]
            if tag in ("Accession", "Title", "Platform-Ref"):
                value = child.attrib.get("ref", "") or (child.text or "").strip()
                add_field(record, "geo_accession" if tag == "Accession" else tag, value)
            elif tag == "Channel":
                channel = child.attrib.get("position", "1")
                for item in child:
                    subtag = item.tag.rsplit("}", 1)[-1]
                    if subtag == "Characteristics":
                        add_field(record, item.attrib.get("tag", "characteristics"), item.text or "")
                    elif subtag in ("Source", "Organism"):
                        field = "source_name" if subtag == "Source" else "organism"
                        add_field(record, f"{field}_ch{channel}", item.text or "")
        if record.get("geo_accession"):
            samples.append(record)
    return samples, dict(info)


def read_csv(path):
    with open_text(path) as handle:
        first = handle.readline()
        delimiter = "\t" if "\t" in first else ","
        handle.seek(0)
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"Missing or duplicate column names: {path}")
        rows = []
        for row in reader:
            if None in row:
                raise ValueError(f"Too many fields in table: {path}")
            rows.append({key_name(k): (v or "").strip() for k, v in row.items()})
        return rows


def open_text(path):
    path = Path(path)
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def read_metadata(path, sample_col=None):
    source = str(Path(path).resolve())
    name = str(path).lower()
    if name.endswith((".tar", ".tgz", ".tar.gz")):
        with tarfile.open(path, "r:*") as archive:
            xmls = [x for x in archive.getmembers() if x.isfile() and x.name.endswith(".xml")]
            if len(xmls) != 1 or xmls[0].size > MAX_METADATA:
                raise ValueError("MINIML archive must contain one metadata XML <= 16 MiB")
            with archive.extractfile(xmls[0]) as handle:
                return parse_miniml(handle, source)
    if name.endswith(".xml"):
        return parse_miniml(path, source)
    with open_text(path) as handle:
        first = handle.readline()
        handle.seek(0)
        if first.startswith("^") or name.endswith((".soft", ".soft.gz")):
            return parse_soft(handle, source)
        if first.startswith("!Series_") or "series_matrix" in name:
            return parse_matrix(handle, source)
    rows = read_csv(path)
    if not rows:
        raise ValueError(f"Empty clinical/sample table: {path}")
    candidates = [key_name(sample_col)] if sample_col else list(IDENTITY_FIELDS)
    column = next((c for c in candidates if c in rows[0]), None)
    if not column:
        raise ValueError("Clinical table needs a sample ID column; use --sample-col")
    for row in rows:
        row["sample"] = row[column]
        row["metadata_source"] = source
    return rows, {}


def expression_samples(path):
    in_matrix_table = False
    columns = None
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                in_matrix_table = True
                continue
            if not in_matrix_table and line.startswith("!"):
                continue
            if line.strip() and not line.startswith("#"):
                delimiter = "\t" if "\t" in line else ","
                columns = next(csv.reader([line], delimiter=delimiter))
                break
    if columns is None:
        if in_matrix_table:
            raise ValueError("Series matrix has no expression table header after !series_matrix_table_begin")
        raise ValueError("Empty expression matrix")
    samples = [x.strip() for x in columns[1:]]
    if not samples or any(not x for x in samples) or len(samples) != len(set(samples)):
        raise ValueError("Expression matrix must have unique, non-empty sample columns")
    return samples


def identities(record):
    return {record[k] for k in IDENTITY_FIELDS if record.get(k)}


def merge_metadata(records):
    merged = {}
    for record in records:
        identity = record.get("geo_accession") or record.get("sample") or record.get("title")
        if not identity:
            raise ValueError("Metadata sample has no usable ID")
        if identity not in merged:
            merged[identity] = dict(record)
        else:
            target = merged[identity]
            for key, value in record.items():
                if not value:
                    continue
                if key == "metadata_source":
                    if value not in target.get(key, "").split(" | "):
                        target[key] = target.get(key, "") + " | " + value
                elif target.get(key) and target[key] != value:
                    raise ValueError(f"Conflicting metadata for {identity}: {key}")
                else:
                    target[key] = value
    return list(merged.values())


def attach_clinical(records, clinical, metadata_key, clinical_key, source):
    metadata_key, clinical_key = key_name(metadata_key), key_name(clinical_key)
    if not records or metadata_key not in set().union(*(set(x) for x in records)):
        raise ValueError(f"Metadata join key not found: {metadata_key}")
    lookup = {}
    for row in clinical:
        value = row.get(clinical_key, "")
        if not value or value in lookup:
            raise ValueError(f"Clinical join key must be unique and non-empty: {clinical_key}")
        lookup[value] = row
    for record in records:
        row = lookup.get(record.get(metadata_key, ""))
        record["clinical_match"] = "matched" if row else "missing"
        if row:
            for key, value in row.items():
                if key != clinical_key:
                    if record.get(key) and record[key] != value:
                        add_field(record, f"clinical_{key}", value)
                    else:
                        add_field(record, key, value)
            record["clinical_source"] = source
    return records


def match_samples(samples, records, explicit=None):
    index = defaultdict(list)
    for i, record in enumerate(records):
        for identity in identities(record):
            index[identity].append(i)
    explicit = explicit or {}
    unknown = set(explicit) - set(samples)
    if unknown:
        raise ValueError("Sample map contains unknown expression samples: " + ", ".join(sorted(unknown)))
    rows, clinical, used = [], [], set()
    for sample in samples:
        requested = explicit.get(sample, sample)
        hits = index.get(requested, [])
        status = "matched" if len(hits) == 1 else "ambiguous" if hits else "unmatched"
        if len(hits) == 1 and hits[0] in used:
            status = "duplicate_assignment"
        record = dict(records[hits[0]]) if status == "matched" else {}
        if status == "matched":
            used.add(hits[0])
        record["sample"] = sample
        record["match_status"] = status
        clinical.append(record)
        rows.append({"sample": sample, "metadata_id": requested, "status": status,
                     "geo_accession": record.get("geo_accession", ""),
                     "title": record.get("title", ""),
                     "match_basis": "explicit_map" if sample in explicit else "exact_identity"})
    for i, record in enumerate(records):
        if i not in used:
            rows.append({"sample": "", "metadata_id": record.get("geo_accession") or record.get("sample") or record.get("title"),
                         "status": "metadata_only", "geo_accession": record.get("geo_accession", ""),
                         "title": record.get("title", ""), "match_basis": ""})
    return clinical, rows


def write_csv(path, rows, first=()):
    fields = list(first)
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with open(path, "w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def grouping_report(records):
    report = ["Sample/clinical grouping candidates (observed metadata, not inferred groups)",
              f"Expression samples: {len(records)}"]
    for key in dict.fromkeys(k for row in records for k in row):
        if key in (*IDENTITY_FIELDS, "metadata_source", "clinical_source", "match_status"):
            continue
        values = Counter(row.get(key, "") for row in records)
        missing = values.pop("", 0)
        if 1 < len(values) <= 20:
            report.append(f"{key}: " + "; ".join(f"{v}={n}" for v, n in values.items()) + f"; missing={missing}")
    for key in ("subject_id", "patient_id", "individual", "patient"):
        counts = Counter(row.get(key, "") for row in records if row.get(key))
        repeated = {v: n for v, n in counts.items() if n > 1}
        if repeated:
            report.append(f"Repeated participants in {key}: {repeated}. Confirm paired/repeated-measure design.")
    report.append("Choose a field, included levels and numerator/denominator before differential analysis.")
    return "\n".join(report) + "\n"


class LinkParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            href = dict(attrs).get("href", "")
            if href:
                self.links.append(href)


def request(url, timeout):
    return urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "transcriptome-kit/geo-data-guide"}), timeout=timeout)


def directory_files(url, timeout):
    with request(url, timeout) as response:
        html = response.read(MAX_METADATA + 1)
    if len(html) > MAX_METADATA:
        raise ValueError("Directory listing exceeds metadata size limit")
    parser = LinkParser()
    parser.feed(html.decode("utf-8", errors="replace"))
    urls = []
    for href in parser.links:
        candidate = urllib.parse.urljoin(url, href)
        if candidate.startswith(url) and not urllib.parse.urlsplit(candidate).path.endswith("/"):
            urls.append(candidate)
    return list(dict.fromkeys(urls))


def file_role(url):
    name = urllib.parse.unquote(urllib.parse.urlsplit(url).path.rsplit("/", 1)[-1]).lower()
    if "series_matrix" in name or name.endswith((".soft.gz", ".soft", "_family.xml.tgz")):
        return "sample_metadata"
    if re.search(r"clinical|phenotyp|metadata|survival|patient|sample.*(?:info|annotation)", name):
        return "clinical_candidate"
    if re.search(r"(?:raw[_-]?)?counts?|read[_-]?counts?", name):
        return "counts_candidate"
    if re.search(r"tpm|fpkm|rpkm", name):
        return "normalized_expression"
    if re.search(r"\.(?:fastq|fq|sra)(?:\.gz)?$", name):
        return "raw_reads"
    if re.search(r"\.cel(?:\.gz)?$", name):
        return "raw_microarray"
    if re.search(r"expr|matrix|processed|normalized", name):
        return "expression_candidate"
    return "other"


def remote_matrix(url, timeout):
    def bounded_lines(stream):
        size = 0
        while True:
            raw = stream.readline(MAX_METADATA + 1)
            if not raw:
                break
            size += len(raw)
            if size > MAX_METADATA:
                raise ValueError("Sample metadata exceeds 16 MiB; download and prepare it locally")
            yield raw.decode("utf-8-sig")
            if raw.startswith(b"!series_matrix_table_begin"):
                break
    with request(url, timeout) as response:
        if url.endswith(".gz"):
            with gzip.GzipFile(fileobj=response) as stream:
                return parse_matrix(bounded_lines(stream), url)
        return parse_matrix(bounded_lines(response), url)


def inspect_series(gse, timeout=20):
    gse = accession(gse)
    base = series_url(gse)
    result = {"gse": gse, "geo_page": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}",
              "directory": base, "files": [], "samples": [], "series": {}, "warnings": []}
    for sub in ("matrix", "soft", "miniml", "suppl"):
        url = base + sub + "/"
        try:
            files = directory_files(url, timeout)
        except (OSError, ValueError) as exc:
            result["warnings"].append(f"{sub} directory not verified: {exc}")
            continue
        for file_url in files:
            result["files"].append({"name": urllib.parse.unquote(file_url.rsplit("/", 1)[-1]),
                                    "url": file_url, "role": file_role(file_url),
                                    "verified": True, "size_bytes": None})
            if sub == "matrix" and "series_matrix" in file_url:
                try:
                    samples, info = remote_matrix(file_url, timeout)
                    result["samples"].extend(samples)
                    for key, vals in info.items():
                        result["series"].setdefault(key, []).extend(vals)
                except (OSError, ValueError, EOFError) as exc:
                    result["warnings"].append(f"Metadata not parsed from {file_url}: {exc}")
    # Series-only SOFT is metadata, not a download of the family expression/platform tables.
    if not result["series"] or not result["samples"]:
        url = result["geo_page"] + "&targ=self&form=text&view=full"
        try:
            with request(url, timeout) as response:
                raw = response.read(MAX_METADATA + 1)
            if len(raw) > MAX_METADATA:
                raise ValueError("GEO metadata exceeds 16 MiB")
            _, info = parse_soft(raw.decode("utf-8").splitlines(), url)
            for key, vals in info.items():
                result["series"].setdefault(key, []).extend(vals)
        except (OSError, ValueError) as exc:
            result["warnings"].append(f"Series metadata not verified: {exc}")
    try:
        result["samples"] = merge_metadata(result["samples"])
    except ValueError as exc:
        result["warnings"].append(str(exc))
        result["samples"] = []
    description = " ".join(x for vals in result["series"].values() for x in vals).lower()
    if re.search(r"single[- ]cell|scrna|single[- ]nucleus", description):
        result["data_type"] = "single_cell_or_mixed"
    elif "high throughput sequencing" in description:
        result["data_type"] = "bulk_rnaseq_candidate"
    elif "expression profiling by array" in description:
        result["data_type"] = "microarray"
    else:
        result["data_type"] = "unknown"
    result["metadata_fields"] = list(dict.fromkeys(k for row in result["samples"] for k in row))
    return result


def render_guide(result):
    gse = result["gse"]
    title = " / ".join(dict.fromkeys(result["series"].get("title", [])))
    lines = [f"# {gse} 数据获取指引", "", title, "", f"[GEO 页面]({result['geo_page']}) · [官方文件目录]({result['directory']})",
             "", f"数据类型：{result['data_type']}；已解析样本：{len(result['samples'])}", "",
             "同时准备表达数据和临床／样本信息。series matrix 可以只有样本信息，不能仅凭文件名认定有表达数值。",
             "文件类型来自名称初筛，使用前核对文件说明与数值；大小未知表示未获取，不表示文件为空。", "",
             "| 用途 | 文件直链 | 大小 |", "|---|---|---|"]
    labels = {"sample_metadata": "临床／样本元数据（必需）", "clinical_candidate": "补充临床表候选（核对字段）",
              "counts_candidate": "原始 counts 候选（测序差异分析优先）", "normalized_expression": "TPM／FPKM 等表达量（非原始 counts）",
              "expression_candidate": "表达矩阵候选", "raw_reads": "原始测序 reads（需先定量）",
              "raw_microarray": "芯片原始文件", "other": "其他补充文件（核对说明）"}
    order = {role: i for i, role in enumerate(labels)}
    for file in sorted(result["files"], key=lambda x: order[x["role"]]):
        name = file["name"].replace("|", "\\|").replace("[", "\\[").replace("]", "\\]")
        lines.append(f"| {labels[file['role']]} | [{name}]({file['url']}) | 未获取 |")
    lines += ["", "## 分组准备", "", "已观察到的字段：" + (", ".join(result["metadata_fields"]) or "尚未解析，请下载元数据后本地整理。")]
    if result["samples"]:
        lines += ["", grouping_report(result["samples"]).rstrip()]
    if not any(f["role"] in ("counts_candidate", "expression_candidate", "normalized_expression") for f in result["files"]):
        lines += ["", "未识别到补充表达矩阵。芯片可能使用 series matrix；测序数据请检查 GEO 页面、SRA 或论文附件。"]
    lines += ["", "下载完成后，用 prepare 同时传入表达矩阵和元数据，生成临床表、样本匹配报告和分组模板。",
              "有独立临床附件时也下载它，按明确的样本／患者键补充字段；缺失临床字段不会自动生成。"]
    if result["warnings"]:
        lines += ["", "## 未验证项", ""] + ["- " + warning for warning in result["warnings"]]
    return "\n".join(lines) + "\n"


def prepare(args):
    samples = expression_samples(args.expr)
    records, series = [], {}
    for path in args.metadata:
        rows, info = read_metadata(path, args.sample_col)
        records.extend(rows)
        series.update(info)
    records = merge_metadata(records)
    if not records:
        raise ValueError("No sample metadata parsed")
    if args.clinical:
        if not args.metadata_key or not args.clinical_key:
            raise ValueError("--clinical requires --metadata-key and --clinical-key")
        records = attach_clinical(records, read_csv(args.clinical), args.metadata_key,
                                  args.clinical_key, str(Path(args.clinical).resolve()))
    explicit = {}
    if args.sample_map:
        for row in read_csv(args.sample_map):
            if not row.get("sample") or not row.get("metadata_id") or row["sample"] in explicit:
                raise ValueError("Sample map requires unique sample and non-empty metadata_id columns")
            explicit[row["sample"]] = row["metadata_id"]
    clinical, matches = match_samples(samples, records, explicit)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix
    write_csv(outdir / f"clinical_{prefix}.csv", clinical, ("sample", "geo_accession", "title"))
    write_csv(outdir / f"{prefix}_sample_match.csv", matches)
    (outdir / f"{prefix}_metadata_raw.json").write_text(json.dumps({"series": series, "samples": records}, ensure_ascii=False, indent=2), encoding="utf-8")
    (outdir / f"{prefix}_grouping_candidates.txt").write_text(grouping_report(clinical), encoding="utf-8")
    group_col = key_name(args.group_col) if args.group_col else None
    if group_col and not any(group_col in row for row in clinical):
        raise ValueError(f"Grouping field not found: {group_col}")
    groups = [{"sample": row["sample"], "group": row.get(group_col, "") if group_col else ""} for row in clinical]
    include_groups = {value.strip() for value in args.include_groups.split(",") if value.strip()}
    if include_groups:
        if not group_col:
            raise ValueError("--include-groups requires --group-col")
        observed = {row["group"] for row in groups if row["group"]}
        unknown = include_groups - observed
        if unknown:
            raise ValueError("Unknown group levels: " + ", ".join(sorted(unknown)))
        groups = [{**row, "group": row["group"] if row["group"] in include_groups else ""} for row in groups]
    write_csv(outdir / f"{prefix}_group_template.csv", groups, ("sample", "group"))
    sample_data = []
    for row, group in zip(clinical, groups):
        included = not (include_groups and not group["group"])
        sample_data.append({**row, **group, "included": str(included).lower()})
    write_csv(outdir / f"{prefix}_analysis_samples.csv", sample_data,
              ("sample", "group", "included", "geo_accession", "title"))
    errors = [row for row in matches if row["sample"] and row["status"] != "matched"]
    if group_col:
        if not include_groups:
            errors += [row for row, group in zip(clinical, groups)
                       if row.get("match_status") == "matched" and not group["group"]]
    manifest = {"expression_file": str(Path(args.expr).resolve()), "data_type": args.data_type,
                "clinical_file": str((outdir / f"clinical_{prefix}.csv").resolve()),
                "group_file": str((outdir / f"{prefix}_group_template.csv").resolve()),
                "group_field": group_col, "grouping_selected": bool(group_col),
                "sample_match_complete": not any(row["match_status"] != "matched" for row in clinical)}
    (outdir / f"{prefix}_input_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Clinical table, sample match report and grouping template: {outdir.resolve()}")
    if errors:
        print("Unmatched/ambiguous samples or missing selected groups; inspect reports before analysis.", file=sys.stderr)
        return 2
    code_path = _write_prepare_repro_code(outdir, prefix, args, group_col, sorted(include_groups))
    print(f"Final reproducible code: {code_path.resolve()}")
    return 0


def _write_prepare_repro_code(outdir: Path, prefix: str, args, group_col, include_groups):
    """Atomically write a clean, commented standalone Python script for the final successful prepare step."""
    import datetime
    import pprint
    import shlex

    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    cmd_parts = ["python", "skills/geo-data-guide/scripts/geo_data.py", "prepare",
                 f"--expr={args.expr}"]
    for m in args.metadata:
        cmd_parts.append(f"--metadata={m}")
    if args.sample_col:
        cmd_parts.append(f"--sample-col={args.sample_col}")
    if args.sample_map:
        cmd_parts.append(f"--sample-map={args.sample_map}")
    if args.clinical:
        cmd_parts.append(f"--clinical={args.clinical}")
    if args.metadata_key:
        cmd_parts.append(f"--metadata-key={args.metadata_key}")
    if args.clinical_key:
        cmd_parts.append(f"--clinical-key={args.clinical_key}")
    if args.group_col:
        cmd_parts.append(f"--group-col={args.group_col}")
    if args.include_groups:
        cmd_parts.append(f"--include-groups={args.include_groups}")
    cmd_parts.extend([f"--data-type={args.data_type}", f"--outdir={args.outdir}", f"--prefix={prefix}"])
    cli_replay = " ".join(shlex.quote(p) for p in cmd_parts)

    params_dict = {
        "expr": str(args.expr),
        "metadata": [str(m) for m in args.metadata],
        "sample_col": args.sample_col,
        "sample_map": args.sample_map,
        "clinical": args.clinical,
        "metadata_key": args.metadata_key,
        "clinical_key": args.clinical_key,
        "group_col": group_col,
        "include_groups": list(include_groups),
        "data_type": args.data_type,
        "outdir": str(outdir),
        "prefix": prefix,
    }
    outputs = [
        f"clinical_{prefix}.csv",
        f"{prefix}_sample_match.csv",
        f"{prefix}_grouping_candidates.txt",
        f"{prefix}_group_template.csv",
        f"{prefix}_analysis_samples.csv",
        f"{prefix}_input_manifest.json",
        f"{prefix}_prepare_code.py",
    ]
    params_repr = pprint.pformat(params_dict, sort_dicts=False, width=100)
    lines = [
        "#!/usr/bin/env python3",
        "# ===========================================================================",
        "# 步骤名称：GEO 表达样本与临床信息匹配及分组表生成",
        "# 所属技能：geo-data-guide / geo_data.py prepare",
        f"# 生成时间：{now}",
        "# 说明：本文件仅记录本步骤最终成功运行的完整代码与参数，不包含中间调试过程。",
        "# ===========================================================================",
        "",
        "# --- 1. 导入所需模块 ---",
        "from pathlib import Path",
        "import subprocess",
        "import sys",
        "",
        "# --- 2. 最终确认的参数配置 ---",
        f"PARAMS = {params_repr}",
        "",
        "# --- 3. 本步骤核心执行代码（含逐段注释） ---",
        "def run_prepare(kit_root: str = '.'):",
        '    """按最终确认的输入文件、匹配键与分组字段重现本步骤。"""',
        "    script = Path(kit_root) / 'skills' / 'geo-data-guide' / 'scripts' / 'geo_data.py'",
        "    # 组装 prepare 子命令参数（表达矩阵 + 元数据文件）",
        "    cmd = [sys.executable, str(script), 'prepare', f\"--expr={PARAMS['expr']}\"]",
        "    for meta_path in PARAMS['metadata']:",
        "        cmd.append(f'--metadata={meta_path}')",
        "    # 可选：样本映射与额外临床表连接参数",
        "    for flag, key in (",
        "        ('--sample-col', 'sample_col'),",
        "        ('--sample-map', 'sample_map'),",
        "        ('--clinical', 'clinical'),",
        "        ('--metadata-key', 'metadata_key'),",
        "        ('--clinical-key', 'clinical_key'),",
        "        ('--group-col', 'group_col'),",
        "    ):",
        "        if PARAMS.get(key):",
        "            cmd.append(f'{flag}={PARAMS[key]}')",
        "    # 若指定了纳入组别，仅保留用户确认的目标分组水平",
        "    if PARAMS.get('include_groups'):",
        "        cmd.append('--include-groups=' + ','.join(PARAMS['include_groups']))",
        "    # 指定数据类型、输出目录与文件前缀并执行",
        "    cmd.extend([",
        "        f\"--data-type={PARAMS['data_type']}\",",
        "        f\"--outdir={PARAMS['outdir']}\",",
        "        f\"--prefix={PARAMS['prefix']}\",",
        "    ])",
        "    subprocess.run(cmd, check=True)",
        "",
        "if __name__ == '__main__':",
        "    run_prepare()",
        "",
        "# --- 4. 套件命令行一键复现参考 ---",
        f"# {cli_replay}",
        "",
        "# --- 5. 本步骤主要产出文件 ---",
    ] + [f"# - {name}" for name in outputs] + [""]

    code_path = outdir / f"{prefix}_prepare_code.py"
    tmp_path = outdir / f"{prefix}_prepare_code.py.tmp"
    tmp_path.write_text("\n".join(lines), encoding="utf-8")
    tmp_path.replace(code_path)
    return code_path


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    links = sub.add_parser("links", help="Verified GEO file links and clinical/grouping guidance")
    links.add_argument("gse", nargs="+")
    links.add_argument("--timeout", type=float, default=20)
    links.add_argument("--outdir", default="./geo_guide")
    local = sub.add_parser("prepare", help="Match local expression samples to clinical/sample metadata")
    local.add_argument("--expr", required=True)
    local.add_argument("--metadata", action="append", required=True)
    local.add_argument("--sample-col")
    local.add_argument("--sample-map")
    local.add_argument("--clinical")
    local.add_argument("--metadata-key")
    local.add_argument("--clinical-key")
    local.add_argument("--group-col")
    local.add_argument("--include-groups", default="", help="Comma-separated levels to include after confirming the grouping field")
    local.add_argument("--data-type", choices=("counts", "tpm", "fpkm", "microarray", "unknown"), default="unknown")
    local.add_argument("--outdir", default="./geo_input")
    local.add_argument("--prefix", default="GEO")
    args = parser.parse_args(argv)
    try:
        if args.command == "prepare":
            if Path(args.prefix).name != args.prefix or re.search(r'[\\/:*?"<>|]', args.prefix):
                raise ValueError("--prefix must be a filename prefix, not a path")
            return prepare(args)
        if args.timeout <= 0:
            raise ValueError("--timeout must be positive")
        outdir = Path(args.outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        complete = True
        for gse in args.gse:
            result = inspect_series(gse, args.timeout)
            guide = render_guide(result)
            (outdir / f"{result['gse']}_download_guide.md").write_text(guide, encoding="utf-8")
            (outdir / f"{result['gse']}_files.json").write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
            write_csv(outdir / f"{result['gse']}_metadata_preview.csv", result["samples"], ("geo_accession", "title"))
            print(guide)
            complete = complete and bool(result["files"])
        return 0 if complete else 2
    except (ValueError, OSError, ET.ParseError, csv.Error, tarfile.TarError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
        sys.stderr.reconfigure(encoding="utf-8")
    except (AttributeError, OSError):
        pass
    sys.exit(main())
