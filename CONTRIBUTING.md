# Contributing

Thanks for helping improve NCBI Protein Downloader.

## Development Setup

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
```

## Pull Request Checklist

- Keep runtime dependencies minimal.
- Add or update tests for changed behavior.
- Update `README.md` when user-facing commands or outputs change.
- Do not commit generated FASTA downloads, reports, manifests, or local API keys.

## Good First Contributions

- More query-file examples for common organisms/protein families
- Additional quality filters, such as maximum `X` residue percentage
- Better report summaries across multiple output folders
- Optional gzip output
