# NCBI Protein Downloader

Batch download complete protein FASTA records from the NCBI Protein database using reusable Entrez query files.

This project is built for researchers who need to run many organism/protein searches without retyping command-line arguments every time. Put your search jobs in a text file, run one command, and get FASTA files plus reproducibility reports.

## Features

- Batch downloads from a plain text query file
- Raw NCBI Protein / Entrez query support
- FASTA output
- Per-job progress bar
- Resume support by default
- Manifest file with query, date, parameters, and downloaded accessions
- CSV report with sequence counts for each job
- Local filtering for unwanted FASTA headers:
  - `partial`
  - `fragment`
  - `fragments`
  - `chain`
  - `synthetic`
  - `construct`
  - `mutant`
- Optional sequence length filtering through your NCBI query using `[SLEN]`
- NCBI API key support through `NCBI_API_KEY`
- No runtime Python package dependencies

## Installation

Clone the repository:

```bash
git clone https://github.com/rk-nishan/ncbi-protein-downloader.git
cd ncbi-protein-downloader
```

Run directly:

```bash
python ncbi_protein_downloader.py --help
```

Or install in editable mode:

```bash
python -m pip install -e .
ncbi-protein-downloader --help
```

On Windows, use `py -3` if `python` points to Python 2:

```powershell
py -3 .\ncbi_protein_downloader.py --help
```

## Quick Start

Edit [example_queries.txt](example_queries.txt). Each non-comment line has this format:

```text
job_name | output_folder | raw_NCBI_Protein_query
```

Example:

```text
bundibugyo_gp | downloads/bundibugyo_gp | (txid565995[Organism:exp]) AND (glycoprotein[Title] OR "GP"[Title] OR "envelope glycoprotein"[Title]) AND (600:700[SLEN])
bundibugyo_sgp | downloads/bundibugyo_sgp | (txid565995[Organism:exp]) AND ("small secreted glycoprotein"[Title] OR "sGP"[Title]) AND (330:400[SLEN])
```

Run all jobs:

```bash
python ncbi_protein_downloader.py --queries-file example_queries.txt
```

Small test run:

```bash
python ncbi_protein_downloader.py --queries-file example_queries.txt --max-results 1 --overwrite
```

## Output

For this query-file line:

```text
bundibugyo_gp | downloads/bundibugyo_gp | (txid565995[Organism:exp]) AND (glycoprotein[Title]) AND (600:700[SLEN])
```

The script writes:

```text
downloads/bundibugyo_gp/
  bundibugyo_gp.faa
  manifest.json
  report.csv
```

`manifest.json` stores reproducibility details, including:

- query
- NCBI database
- date/time
- command parameters
- downloaded accessions

`report.csv` stores counts:

- matched records from NCBI
- scanned records
- skipped records
- downloaded records
- output FASTA path

## Query Notes

Use NCBI Protein database query syntax. Common fields:

```text
"Homo sapiens"[Organism]
txid9606[Organism:exp]
"surface glycoprotein"[Title]
1200:1300[SLEN]
srcdb_refseq[PROP]
```

`srcdb_refseq[PROP]` means only records from RefSeq. It is optional.

Recommended style:

```text
(txid565995[Organism:exp]) AND ("glycoprotein"[Title]) AND (600:700[SLEN])
```

The script applies incomplete/unwanted sequence filtering locally against the FASTA header. You do not need to put this block in every query:

```text
NOT (partial[Title] OR fragment[Title] OR chain[Title] OR mutant[Title] OR synthetic[Title] OR construct[Title])
```

Local filtering is safer because Entrez can translate `NOT` expressions in surprising ways, while local filtering checks the actual downloaded FASTA header before saving.

## NCBI Usage

NCBI recommends including an email address with API requests:

```bash
export NCBI_EMAIL="you@example.com"
```

On Windows PowerShell:

```powershell
$env:NCBI_EMAIL = "you@example.com"
```

For higher request limits, set an NCBI API key:

```bash
export NCBI_API_KEY="your_api_key"
```

Without an API key, the script limits requests to 3 per second. With an API key, it uses 10 per second.

## CLI Mode

You can still run a one-off search without a query file:

```bash
python ncbi_protein_downloader.py \
  --taxon 2697049 \
  --protein "surface glycoprotein" \
  --min-length 1200 \
  --max-length 1300 \
  --out-dir downloads/spike
```

Multiple proteins:

```bash
python ncbi_protein_downloader.py \
  --organism "Homo sapiens" \
  --protein "hemoglobin subunit beta" \
  --protein "hemoglobin subunit alpha" \
  --min-length 100 \
  --max-length 200 \
  --out-dir downloads/human_hemoglobin
```

## Development

Run tests:

```bash
python -m unittest discover -s tests -v
```

Compile check:

```bash
python -m py_compile ncbi_protein_downloader.py
```

## License

MIT License. See [LICENSE](LICENSE).
