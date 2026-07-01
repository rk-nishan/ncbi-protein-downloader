#!/usr/bin/env python3
from __future__ import print_function

import sys

if sys.version_info < (3, 8):
    sys.stderr.write(
        "This script requires Python 3.8 or newer. On this machine try: py -3 ncbi_protein_downloader.py --help\n"
    )
    sys.exit(1)

import argparse
import csv
import json
import os
import re
import socket
import time
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen


EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DATABASE = "protein"
__version__ = "0.1.0"
DEFAULT_EXCLUDE_TITLE_TERMS = [
    "partial",
    "fragment",
    "fragments",
    "chain",
    "synthetic",
    "construct",
    "mutant",
]


class RateLimiter:
    def __init__(self, requests_per_second):
        self.min_interval = 1.0 / float(requests_per_second)
        self.last_request_at = 0.0

    def wait(self):
        elapsed = time.monotonic() - self.last_request_at
        if elapsed < self.min_interval:
            time.sleep(self.min_interval - elapsed)
        self.last_request_at = time.monotonic()


def utc_now():
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def clean_phrase(value):
    return str(value).replace('"', "").strip()


def sanitize_filename(value):
    value = clean_phrase(value).lower()
    value = re.sub(r"[^a-z0-9._-]+", "_", value)
    value = value.strip("._-")
    return value[:90] or "protein"


def ordered_unique(values):
    seen = set()
    result = []
    for value in values:
        if value and value not in seen:
            seen.add(value)
            result.append(value)
    return result


def parse_accession_from_header(header):
    token = header[1:].strip().split(None, 1)[0]
    if "|" not in token:
        return token

    parts = [part for part in token.split("|") if part]
    accession_pattern = re.compile(r"^[A-Z][A-Z0-9_]*\d+(?:\.\d+)?$")
    for part in reversed(parts):
        if accession_pattern.match(part):
            return part
    return token


def extract_accessions_from_fasta_text(fasta_text):
    accessions = []
    for line in fasta_text.splitlines():
        if line.startswith(">"):
            accessions.append(parse_accession_from_header(line))
    return accessions


def split_fasta_records(fasta_text):
    records = []
    current = []
    for line in fasta_text.splitlines():
        if line.startswith(">") and current:
            records.append("\n".join(current) + "\n")
            current = [line]
        elif line.startswith(">") or current:
            current.append(line)

    if current:
        records.append("\n".join(current) + "\n")
    return records


def fasta_record_header(record):
    return record.splitlines()[0] if record else ""


def fasta_record_sequence_length(record):
    lines = record.splitlines()[1:]
    sequence = "".join(line.strip() for line in lines)
    return len(re.sub(r"[^A-Za-z*]", "", sequence))


def title_has_excluded_term(header, exclude_terms):
    lower_header = header.lower()
    for term in exclude_terms:
        pattern = r"(?<![a-z0-9]){}(?![a-z0-9])".format(re.escape(term.lower()))
        if re.search(pattern, lower_header):
            return True
    return False


def filter_fasta_records(records, args, exclude_terms, existing_accessions):
    accepted_records = []
    accepted_accessions = []
    skipped = 0

    for record in records:
        header = fasta_record_header(record)
        accession = parse_accession_from_header(header)
        sequence_length = fasta_record_sequence_length(record)

        if accession in existing_accessions:
            skipped += 1
            continue
        if title_has_excluded_term(header, exclude_terms):
            skipped += 1
            continue
        if args.min_length is not None and sequence_length < args.min_length:
            skipped += 1
            continue
        if args.max_length is not None and sequence_length > args.max_length:
            skipped += 1
            continue

        accepted_records.append(record)
        accepted_accessions.append(accession)
        existing_accessions.add(accession)

    return accepted_records, accepted_accessions, skipped


def parse_existing_fasta(path):
    accessions = []
    if not path.exists():
        return accessions

    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                accessions.append(parse_accession_from_header(line))
    return accessions


def build_query(args, protein_name, exclude_terms=None):
    identity_parts = []
    filter_parts = []

    if args.organism:
        identity_parts.append('"{}"[Organism]'.format(clean_phrase(args.organism)))
    else:
        identity_parts.append("txid{}[Organism:exp]".format(args.taxon))

    identity_parts.append('"{}"[Title]'.format(clean_phrase(protein_name)))

    if args.min_length is not None or args.max_length is not None:
        min_length = args.min_length if args.min_length is not None else 0
        max_length = args.max_length if args.max_length is not None else 10000000
        filter_parts.append("{}:{}[SLEN]".format(min_length, max_length))

    if args.extra_query:
        filter_parts.append("({})".format(args.extra_query.strip()))

    query = " AND ".join("({})".format(part) for part in identity_parts)
    if filter_parts:
        query = "{} AND {}".format(query, " AND ".join("({})".format(part) for part in filter_parts))
    return query


def ncbi_request(endpoint, params, args, limiter, expect_json=False):
    request_params = dict(params)
    if args.api_key:
        request_params["api_key"] = args.api_key
    if args.email:
        request_params["email"] = args.email
    if args.tool:
        request_params["tool"] = args.tool

    url = "{}/{}?{}".format(EUTILS_BASE, endpoint, urlencode(request_params))
    headers = {"User-Agent": "{} ({})".format(args.tool, args.email or "no-email-provided")}
    delay = 1.0

    for attempt in range(1, args.retries + 1):
        limiter.wait()
        try:
            request = Request(url, headers=headers)
            with urlopen(request, timeout=args.timeout) as response:
                body = response.read().decode("utf-8", errors="replace")
                if expect_json:
                    return json.loads(body)
                return body
        except HTTPError as exc:
            retryable = exc.code in (429, 500, 502, 503, 504)
            if not retryable or attempt == args.retries:
                body = exc.read().decode("utf-8", errors="replace")
                raise RuntimeError("NCBI request failed with HTTP {}: {}".format(exc.code, body[:500]))
        except (URLError, socket.timeout) as exc:
            if attempt == args.retries:
                raise RuntimeError("NCBI request failed after {} attempts: {}".format(args.retries, exc))

        time.sleep(delay)
        delay = min(delay * 2.0, 30.0)

    raise RuntimeError("NCBI request failed unexpectedly")


def esearch(query, args, limiter):
    data = ncbi_request(
        "esearch.fcgi",
        {
            "db": DATABASE,
            "term": query,
            "retmode": "json",
            "retmax": "0",
            "usehistory": "y",
        },
        args,
        limiter,
        expect_json=True,
    )
    result = data.get("esearchresult", {})
    count = int(result.get("count", "0"))
    return {
        "count": count,
        "query_key": result.get("querykey"),
        "web_env": result.get("webenv"),
    }


def efetch_fasta(search_result, retstart, retmax, args, limiter):
    return ncbi_request(
        "efetch.fcgi",
        {
            "db": DATABASE,
            "query_key": search_result["query_key"],
            "WebEnv": search_result["web_env"],
            "retstart": str(retstart),
            "retmax": str(retmax),
            "rettype": "fasta",
            "retmode": "text",
        },
        args,
        limiter,
        expect_json=False,
    )


def print_progress(label, current, total, suffix=None):
    width = 32
    if total <= 0:
        percent = 100.0
        filled = width
    else:
        percent = min(100.0, (float(current) / float(total)) * 100.0)
        filled = int(width * min(current, total) / float(total))
    bar = "#" * filled + "-" * (width - filled)
    suffix_text = " {}".format(suffix) if suffix else ""
    sys.stdout.write("\r{} [{}] {}/{} ({:5.1f}%){}".format(label, bar, current, total, percent, suffix_text))
    sys.stdout.flush()


def append_fasta(path, fasta_text):
    if not fasta_text.strip():
        return

    needs_newline = path.exists() and path.stat().st_size > 0
    with path.open("ab") as handle:
        if needs_newline:
            handle.write(b"\n")
        handle.write(fasta_text.encode("utf-8"))
        if not fasta_text.endswith("\n"):
            handle.write(b"\n")


def write_manifest(path, manifest):
    manifest["updated_at"] = utc_now()
    tmp_path = path.with_suffix(path.suffix + ".tmp")
    with tmp_path.open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    tmp_path.replace(path)


def write_report(path, rows):
    fieldnames = [
        "protein",
        "matched_count",
        "scanned_count",
        "skipped_by_client_filter",
        "resume_from",
        "downloaded_this_run",
        "total_downloaded",
        "output_fasta",
        "status",
        "query",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def split_query_file_line(line):
    if "\t" in line:
        return [part.strip() for part in line.split("\t", 2)]
    if " | " in line:
        return [part.strip() for part in line.split(" | ", 2)]
    return [line.strip()]


def strip_outer_quotes(value):
    value = value.strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in ("'", '"'):
        return value[1:-1].strip()
    return value


def read_query_jobs(queries_file, batch_root, parser):
    queries_path = Path(queries_file)
    if not queries_path.exists():
        parser.error("Queries file does not exist: {}".format(queries_path))

    jobs = []
    seen_outputs = {}
    with queries_path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue

            parts = split_query_file_line(stripped)
            lower_parts = [part.lower() for part in parts]
            if lower_parts in (
                ["name", "out_dir", "query"],
                ["name", "output_folder", "query"],
                ["job_name", "output_folder", "query"],
                ["out_dir", "query"],
                ["output_folder", "query"],
            ):
                continue

            if len(parts) == 3:
                name = strip_outer_quotes(parts[0])
                out_dir_text = strip_outer_quotes(parts[1])
                query = parts[2].strip()
            elif len(parts) == 2:
                name = "query_{:03d}".format(len(jobs) + 1)
                out_dir_text = strip_outer_quotes(parts[0])
                query = parts[1].strip()
            else:
                parser.error(
                    "Invalid line {} in {}. Use: name<TAB>out_dir<TAB>query or name | out_dir | query".format(
                        line_number, queries_path
                    )
                )

            if not name:
                parser.error("Line {} has an empty name.".format(line_number))
            if not out_dir_text:
                parser.error("Line {} has an empty output folder.".format(line_number))
            if not query:
                parser.error("Line {} has an empty NCBI query.".format(line_number))

            out_dir = Path(out_dir_text)
            if not out_dir.is_absolute():
                out_dir = Path(batch_root) / out_dir

            output_key = (str(out_dir).lower(), sanitize_filename(name).lower())
            if output_key in seen_outputs:
                parser.error(
                    "Line {} would write to the same FASTA as line {}. Use a unique job name or output folder.".format(
                        line_number, seen_outputs[output_key]
                    )
                )
            seen_outputs[output_key] = line_number

            jobs.append(
                {
                    "name": name,
                    "out_dir": out_dir,
                    "query": query,
                    "line_number": line_number,
                }
            )

    if not jobs:
        parser.error("Queries file has no jobs: {}".format(queries_path))
    return jobs


def read_json_file(path):
    if not path.exists():
        return None
    try:
        with path.open("r", encoding="utf-8") as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return None


def find_previous_entry(out_dir, job_name, query, current_max_results):
    manifest = read_json_file(Path(out_dir) / "manifest.json")
    if not manifest:
        return None

    previous_max_results = manifest.get("parameters", {}).get("max_results")
    can_reuse_fetched_offset = previous_max_results == current_max_results

    for entry in reversed(manifest.get("proteins", [])):
        if entry.get("protein") == job_name and entry.get("query") == query:
            if can_reuse_fetched_offset:
                return entry
            entry = dict(entry)
            entry.pop("fetched_count", None)
            return entry
    return None


def read_protein_names(args, parser):
    proteins = []
    if args.protein:
        proteins.extend(args.protein)

    if args.proteins_file:
        proteins_path = Path(args.proteins_file)
        if not proteins_path.exists():
            parser.error("Protein file does not exist: {}".format(proteins_path))
        with proteins_path.open("r", encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if line and not line.startswith("#"):
                    proteins.append(line)

    proteins = ordered_unique(clean_phrase(protein) for protein in proteins if clean_phrase(protein))
    if not proteins:
        parser.error("Provide at least one --protein or a --proteins-file.")
    return proteins


def make_cli_jobs(args):
    jobs = []
    for protein_name in args.protein_names:
        jobs.append(
            {
                "name": protein_name,
                "out_dir": Path(args.out_dir),
                "query": build_query(args, protein_name),
                "source": "cli",
            }
        )
    return jobs


def download_job(args, job, exclude_terms, manifest, report_rows, limiter):
    job_name = job["name"]
    query = job["query"]
    out_dir = Path(job["out_dir"])
    if not args.dry_run:
        out_dir.mkdir(parents=True, exist_ok=True)
    output_fasta = out_dir / "{}.faa".format(sanitize_filename(job_name))

    if args.overwrite and output_fasta.exists():
        output_fasta.unlink()

    existing_accessions = parse_existing_fasta(output_fasta)
    resume_from = len(existing_accessions)
    previous_entry = None if args.overwrite else find_previous_entry(out_dir, job_name, query, args.max_results)
    fetched_from = resume_from
    if previous_entry and previous_entry.get("fetched_count") is not None:
        fetched_from = max(resume_from, int(previous_entry.get("fetched_count", resume_from)))

    entry = {
        "protein": job_name,
        "query": query,
        "database": DATABASE,
        "output_fasta": str(output_fasta),
        "source": job.get("source", "query_file"),
        "line_number": job.get("line_number"),
        "matched_count": 0,
        "resume_from": resume_from,
        "fetched_from": fetched_from,
        "fetched_count": fetched_from,
        "skipped_by_client_filter": 0,
        "downloaded_count": resume_from,
        "downloaded_accessions": ordered_unique(existing_accessions),
        "status": "pending",
    }
    manifest["proteins"].append(entry)
    if not args.dry_run:
        write_manifest(out_dir / "manifest.json", manifest)

    print("\nSearching: {}".format(job_name))
    print("Query: {}".format(query))
    if exclude_terms:
        print("Local complete-sequence exclusions: {}".format(", ".join(exclude_terms)))

    if args.dry_run:
        entry["status"] = "dry_run"
        report_rows.append(
            {
                "protein": job_name,
                "matched_count": "",
                "scanned_count": fetched_from,
                "skipped_by_client_filter": "",
                "resume_from": resume_from,
                "downloaded_this_run": 0,
                "total_downloaded": resume_from,
                "output_fasta": str(output_fasta),
                "status": "dry_run",
                "query": query,
            }
        )
        return

    search_result = esearch(query, args, limiter)
    matched_count = search_result["count"]
    target_count = matched_count
    if args.max_results is not None:
        target_count = min(target_count, args.max_results)

    entry["matched_count"] = matched_count
    entry["target_count"] = target_count

    if matched_count == 0:
        entry["status"] = "no_matches"
        report_rows.append(
            {
                "protein": job_name,
                "matched_count": 0,
                "scanned_count": fetched_from,
                "skipped_by_client_filter": 0,
                "resume_from": resume_from,
                "downloaded_this_run": 0,
                "total_downloaded": resume_from,
                "output_fasta": str(output_fasta),
                "status": "no_matches",
                "query": query,
            }
        )
        write_manifest(out_dir / "manifest.json", manifest)
        print("No matches found.")
        return

    if not search_result["query_key"] or not search_result["web_env"]:
        raise RuntimeError("NCBI did not return a usable history token for query: {}".format(query))

    downloaded_this_run = 0
    skipped_by_client_filter = 0
    saved_count = resume_from
    fetched_count = min(fetched_from, matched_count)
    existing_accession_set = set(existing_accessions)
    progress_total = target_count if args.max_results is not None else matched_count
    progress_current = saved_count if args.max_results is not None else fetched_count
    print_progress(
        "Downloading {}".format(job_name[:24]),
        min(progress_current, progress_total),
        progress_total,
        "saved {}, scanned {}/{}".format(saved_count, fetched_count, matched_count),
    )

    while fetched_count < matched_count:
        if args.max_results is not None and saved_count >= target_count:
            break

        batch_size = min(args.batch_size, matched_count - fetched_count)

        fasta_text = efetch_fasta(search_result, fetched_count, batch_size, args, limiter)
        records = split_fasta_records(fasta_text)

        if not records:
            entry["status"] = "stopped_empty_batch"
            break

        fetched_count += len(records)
        accepted_records, new_accessions, skipped = filter_fasta_records(
            records, args, exclude_terms, existing_accession_set
        )
        skipped_by_client_filter += skipped

        if args.max_results is not None:
            accepted_records = accepted_records[: max(target_count - saved_count, 0)]
            new_accessions = new_accessions[: max(target_count - saved_count, 0)]

        if accepted_records:
            append_fasta(output_fasta, "".join(accepted_records))
            downloaded_this_run += len(new_accessions)
            saved_count += len(new_accessions)

        entry["fetched_count"] = fetched_count
        entry["skipped_by_client_filter"] = skipped_by_client_filter
        entry["downloaded_count"] = saved_count
        entry["downloaded_accessions"] = ordered_unique(entry["downloaded_accessions"] + new_accessions)
        entry["status"] = "downloading"
        write_manifest(out_dir / "manifest.json", manifest)
        progress_current = saved_count if args.max_results is not None else fetched_count
        print_progress(
            "Downloading {}".format(job_name[:24]),
            min(progress_current, progress_total),
            progress_total,
            "saved {}, scanned {}/{}".format(saved_count, fetched_count, matched_count),
        )

        if len(records) < batch_size:
            break

    print()
    entry["fetched_count"] = fetched_count
    entry["skipped_by_client_filter"] = skipped_by_client_filter
    entry["downloaded_count"] = saved_count
    entry["downloaded_accessions"] = ordered_unique(entry["downloaded_accessions"])
    if args.max_results is not None and saved_count >= target_count:
        entry["status"] = "complete"
    elif fetched_count >= matched_count:
        entry["status"] = "complete"
    else:
        entry["status"] = entry.get("status", "partial")

    report_rows.append(
        {
            "protein": job_name,
            "matched_count": matched_count,
            "scanned_count": fetched_count,
            "skipped_by_client_filter": skipped_by_client_filter,
            "resume_from": resume_from,
            "downloaded_this_run": downloaded_this_run,
            "total_downloaded": saved_count,
            "output_fasta": str(output_fasta),
            "status": entry["status"],
            "query": query,
        }
    )
    write_manifest(out_dir / "manifest.json", manifest)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Download complete protein FASTA sequences from NCBI Protein by query file or organism/taxon and protein title.",
        epilog=(
            "Query file format: job_name | output_folder | raw NCBI Protein query. "
            "Example: spike | downloads/spike | (txid2697049[Organism:exp]) AND "
            '("surface glycoprotein"[Title]) AND (1200:1300[SLEN])'
        ),
    )
    parser.add_argument("--version", action="version", version="%(prog)s {}".format(__version__))
    organism_group = parser.add_mutually_exclusive_group()
    organism_group.add_argument("--organism", help='Organism name, for example "Homo sapiens".')
    organism_group.add_argument("--taxon", type=int, help="NCBI Taxonomy ID, for example 9606.")

    parser.add_argument(
        "--queries-file",
        help="Batch file with one job per line: name | output_folder | raw NCBI Protein query.",
    )
    parser.add_argument("--protein", action="append", help="Protein name/title. Repeat for multiple proteins.")
    parser.add_argument("--proteins-file", help="Text file with one protein name per line.")
    parser.add_argument("--min-length", type=int, help="Minimum protein sequence length.")
    parser.add_argument("--max-length", type=int, help="Maximum protein sequence length.")
    parser.add_argument("--extra-query", help="Extra raw Entrez query added with AND.")
    parser.add_argument(
        "--exclude-title",
        action="append",
        default=[],
        help="Extra FASTA header/title word to exclude locally. Defaults already exclude partial, fragment(s), chain, synthetic, construct, mutant.",
    )
    parser.add_argument(
        "--no-default-excludes",
        action="store_true",
        help="Do not apply the default local complete-sequence exclusion terms.",
    )
    parser.add_argument("--out-dir", default="ncbi_protein_downloads", help="Output directory.")
    parser.add_argument("--batch-size", type=int, default=200, help="Number of records fetched per NCBI request.")
    parser.add_argument("--max-results", type=int, help="Optional cap for testing or small runs.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing FASTA files instead of resuming.")
    parser.add_argument("--dry-run", action="store_true", help="Print generated queries without downloading.")
    parser.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="NCBI API key. Defaults to NCBI_API_KEY.")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"), help="Email for NCBI requests. Defaults to NCBI_EMAIL.")
    parser.add_argument("--tool", default="ncbi_protein_downloader", help="Tool name sent to NCBI.")
    parser.add_argument("--timeout", type=int, default=60, help="Request timeout in seconds.")
    parser.add_argument("--retries", type=int, default=5, help="Retry attempts for temporary NCBI/network errors.")

    args = parser.parse_args()

    if args.taxon is not None and args.taxon <= 0:
        parser.error("--taxon must be a positive integer.")
    if args.min_length is not None and args.min_length < 0:
        parser.error("--min-length must be zero or greater.")
    if args.max_length is not None and args.max_length < 0:
        parser.error("--max-length must be zero or greater.")
    if args.min_length is not None and args.max_length is not None and args.min_length > args.max_length:
        parser.error("--min-length cannot be greater than --max-length.")
    if args.batch_size <= 0:
        parser.error("--batch-size must be greater than zero.")
    if args.max_results is not None and args.max_results <= 0:
        parser.error("--max-results must be greater than zero.")
    if args.retries <= 0:
        parser.error("--retries must be greater than zero.")

    using_cli_query_parts = bool(args.organism or args.taxon or args.protein or args.proteins_file)
    if args.queries_file:
        if using_cli_query_parts:
            parser.error("Use either --queries-file OR --organism/--taxon with --protein, not both.")
        args.protein_names = []
        args.query_jobs = read_query_jobs(args.queries_file, Path("."), parser)
    else:
        if args.organism is None and args.taxon is None:
            parser.error("Provide --queries-file, or provide --organism/--taxon with --protein.")
        args.protein_names = read_protein_names(args, parser)
        args.query_jobs = make_cli_jobs(args)
    return args


def main():
    args = parse_args()

    if not args.email:
        print(
            "Note: NCBI recommends including an email. You can pass --email you@example.com or set NCBI_EMAIL.",
            file=sys.stderr,
        )

    exclude_terms = []
    if not args.no_default_excludes:
        exclude_terms.extend(DEFAULT_EXCLUDE_TITLE_TERMS)
    exclude_terms.extend(args.exclude_title or [])
    exclude_terms = ordered_unique(clean_phrase(term) for term in exclude_terms if clean_phrase(term))

    requests_per_second = 10 if args.api_key else 3
    limiter = RateLimiter(requests_per_second)
    manifests = {}
    report_rows_by_dir = {}

    for job in args.query_jobs:
        out_dir = Path(job["out_dir"])
        if not args.dry_run:
            out_dir.mkdir(parents=True, exist_ok=True)

        if out_dir not in manifests:
            manifests[out_dir] = {
                "created_at": utc_now(),
                "updated_at": utc_now(),
                "database": DATABASE,
                "parameters": {
                    "mode": "queries_file" if args.queries_file else "cli",
                    "queries_file": args.queries_file,
                    "organism": args.organism,
                    "taxon": args.taxon,
                    "proteins": args.protein_names,
                    "min_length": args.min_length,
                    "max_length": args.max_length,
                    "extra_query": args.extra_query,
                    "exclude_title_terms": exclude_terms,
                    "batch_size": args.batch_size,
                    "max_results": args.max_results,
                    "resume": not args.overwrite,
                    "api_key_used": bool(args.api_key),
                    "email": args.email,
                    "tool": args.tool,
                },
                "proteins": [],
            }
            report_rows_by_dir[out_dir] = []

        download_job(args, job, exclude_terms, manifests[out_dir], report_rows_by_dir[out_dir], limiter)
        if not args.dry_run:
            write_report(out_dir / "report.csv", report_rows_by_dir[out_dir])
            write_manifest(out_dir / "manifest.json", manifests[out_dir])

    if not args.dry_run:
        for out_dir, manifest in manifests.items():
            write_manifest(out_dir / "manifest.json", manifest)
            write_report(out_dir / "report.csv", report_rows_by_dir[out_dir])

    print("\nDone.")
    print("Completed jobs: {}".format(len(args.query_jobs)))
    if len(manifests) == 1:
        only_out_dir = next(iter(manifests.keys()))
        print("Manifest: {}".format(only_out_dir / "manifest.json"))
        print("Report:   {}".format(only_out_dir / "report.csv"))
    else:
        print("Output folders:")
        for out_dir in manifests:
            print("  {}".format(out_dir))


if __name__ == "__main__":
    main()
