py -3 .\ncbi_protein_downloader.py `
  --taxon 2697049 `
  --protein "surface glycoprotein" `
  --min-length 1200 `
  --max-length 1300 `
  --extra-query "srcdb_refseq[PROP]" `
  --max-results 1 `
  --out-dir ".\test_downloads" `
  --overwrite
