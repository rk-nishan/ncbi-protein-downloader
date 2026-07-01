import argparse
import tempfile
import unittest
from pathlib import Path

import ncbi_protein_downloader as downloader


class QuietParser(argparse.ArgumentParser):
    def error(self, message):
        raise SystemExit(message)


class CoreFunctionTests(unittest.TestCase):
    def test_sanitize_filename(self):
        self.assertEqual(downloader.sanitize_filename("Spike Glycoprotein"), "spike_glycoprotein")
        self.assertEqual(downloader.sanitize_filename(' "GP/Protein:*?" '), "gp_protein")

    def test_query_file_pipe_format(self):
        parser = QuietParser()
        with tempfile.TemporaryDirectory() as tmpdir:
            query_file = Path(tmpdir) / "queries.txt"
            query_file.write_text(
                "# comment\n"
                "spike | downloads/spike | (txid2697049[Organism:exp]) AND (\"surface glycoprotein\"[Title])\n",
                encoding="utf-8",
            )

            jobs = downloader.read_query_jobs(query_file, Path("."), parser)

        self.assertEqual(len(jobs), 1)
        self.assertEqual(jobs[0]["name"], "spike")
        self.assertEqual(str(jobs[0]["out_dir"]), str(Path("downloads/spike")))
        self.assertIn("surface glycoprotein", jobs[0]["query"])

    def test_query_file_rejects_duplicate_output(self):
        parser = QuietParser()
        with tempfile.TemporaryDirectory() as tmpdir:
            query_file = Path(tmpdir) / "queries.txt"
            query_file.write_text(
                "spike | downloads/spike | query one\n"
                "spike | downloads/spike | query two\n",
                encoding="utf-8",
            )

            with self.assertRaises(SystemExit):
                downloader.read_query_jobs(query_file, Path("."), parser)

    def test_filter_fasta_records(self):
        args = argparse.Namespace(min_length=5, max_length=20)
        records = downloader.split_fasta_records(
            ">ABC123.1 complete protein [Example]\nMABCDE\n"
            ">ABC124.1 partial protein [Example]\nMABCDE\n"
            ">ABC125.1 long protein [Example]\nMABCDEFGHIJKLMNOPQRST\n"
            ">ABC123.1 duplicate protein [Example]\nMABCDE\n"
        )

        accepted, accessions, skipped = downloader.filter_fasta_records(
            records,
            args,
            ["partial"],
            set(),
        )

        self.assertEqual(len(accepted), 1)
        self.assertEqual(accessions, ["ABC123.1"])
        self.assertEqual(skipped, 3)

    def test_build_query_from_cli_parts(self):
        args = argparse.Namespace(
            organism=None,
            taxon=2697049,
            min_length=1200,
            max_length=1300,
            extra_query="srcdb_refseq[PROP]",
        )

        query = downloader.build_query(args, "surface glycoprotein")

        self.assertIn("txid2697049[Organism:exp]", query)
        self.assertIn('"surface glycoprotein"[Title]', query)
        self.assertIn("1200:1300[SLEN]", query)
        self.assertIn("srcdb_refseq[PROP]", query)


if __name__ == "__main__":
    unittest.main()
