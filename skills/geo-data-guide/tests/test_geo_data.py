import argparse
import csv
import gzip
import os
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import geo_data


class AccessionAndMetadataTests(unittest.TestCase):
    def test_series_bucket_boundaries(self):
        self.assertTrue(geo_data.series_url("GSE1").endswith("/GSEnnn/GSE1/"))
        self.assertTrue(geo_data.series_url("GSE100").endswith("/GSEnnn/GSE100/"))
        self.assertTrue(geo_data.series_url("GSE62452").endswith("/GSE62nnn/GSE62452/"))

    def test_series_matrix_preserves_sample_ids_and_clinical_fields(self):
        text = [
            '!Series_title\t"Study"',
            '!Sample_geo_accession\t"GSM2"\t"GSM1"',
            '!Sample_title\t"Patient B"\t"Patient A"',
            '!Sample_characteristics_ch1\t"disease state: case"\t"disease state: control"',
            '!series_matrix_table_begin',
        ]
        samples, study = geo_data.parse_matrix(text, "fixture")
        self.assertEqual([row["geo_accession"] for row in samples], ["GSM2", "GSM1"])
        self.assertEqual([row["disease_state"] for row in samples], ["case", "control"])
        self.assertEqual(study["title"], ["Study"])

    def test_ambiguous_matches_are_reported(self):
        metadata = [
            {"geo_accession": "GSM1", "title": "Shared title"},
            {"geo_accession": "GSM2", "title": "Shared title"},
        ]
        clinical, matches = geo_data.match_samples(["Shared title"], metadata)
        self.assertEqual(matches[0]["status"], "ambiguous")
        self.assertEqual(clinical[0]["match_status"], "ambiguous")

    def test_prepare_writes_group_sheet_aligned_by_sample_name(self):
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            expr = root / "counts.tsv.gz"
            with gzip.open(expr, "wt", encoding="utf-8") as handle:
                handle.write("gene\tS-control\tS-case\nENSG1\t8\t19\n")
            metadata = root / "series_matrix.txt"
            metadata.write_text(
                '!Sample_geo_accession\t"GSM2"\t"GSM1"\n'
                '!Sample_title\t"S-case"\t"S-control"\n'
                '!Sample_characteristics_ch1\t"disease state: case"\t"disease state: control"\n'
                '!series_matrix_table_begin\n', encoding="utf-8")
            outdir = root / "out"
            args = argparse.Namespace(
                expr=str(expr), metadata=[str(metadata)], sample_col=None,
                clinical=None, metadata_key=None, clinical_key=None, sample_map=None,
                group_col="disease_state", include_groups="case,control",
                outdir=str(outdir), prefix="study", data_type="counts")

            self.assertEqual(geo_data.prepare(args), 0)
            with (outdir / "study_analysis_samples.csv").open(encoding="utf-8-sig", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual([row["sample"] for row in rows], ["S-control", "S-case"])
            self.assertEqual([row["geo_accession"] for row in rows], ["GSM1", "GSM2"])
            self.assertEqual([row["group"] for row in rows], ["control", "case"])
            self.assertTrue(all(row["included"] == "true" for row in rows))

    def test_prepare_uses_series_matrix_header_as_expression_sample_ids(self):
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            matrix = root / "series_matrix.txt"
            matrix.write_text(
                '!Series_title\t"Small study"\n'
                '!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
                '!Sample_title\t"Control A"\t"Case A"\n'
                '!Sample_characteristics_ch1\t"disease state: control"\t"disease state: case"\n'
                '!series_matrix_table_begin\n'
                'ID_REF\tGSM1\tGSM2\n'
                'probe_1\t4.2\t8.1\n', encoding="utf-8")
            args = argparse.Namespace(
                expr=str(matrix), metadata=[str(matrix)], sample_col=None,
                clinical=None, metadata_key=None, clinical_key=None, sample_map=None,
                group_col="disease_state", include_groups="control,case",
                outdir=str(root / "out"), prefix="study", data_type="microarray")

            self.assertEqual(geo_data.prepare(args), 0)
            with (root / "out" / "study_sample_match.csv").open(encoding="utf-8-sig", newline="") as handle:
                matches = list(csv.DictReader(handle))
            self.assertEqual([row["sample"] for row in matches if row["sample"]], ["GSM1", "GSM2"])
            self.assertTrue(all(row["status"] == "matched" for row in matches if row["sample"]))

    def test_explicitly_excluded_levels_are_marked(self):
        with tempfile.TemporaryDirectory() as root:
            root = Path(root)
            expr = root / "counts.tsv"
            expr.write_text("gene\tA\tB\nENSG1\t8\t19\n", encoding="utf-8")
            meta = root / "metadata.csv"
            meta.write_text("sample,group\nA,control\nB,case\n", encoding="utf-8")
            outdir = root / "out"
            args = argparse.Namespace(
                expr=str(expr), metadata=[str(meta)], sample_col=None,
                clinical=None, metadata_key=None, clinical_key=None, sample_map=None,
                group_col="group", include_groups="control", outdir=str(outdir),
                prefix="study", data_type="counts")
            self.assertEqual(geo_data.prepare(args), 0)
            with (outdir / "study_analysis_samples.csv").open(encoding="utf-8-sig", newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual([row["included"] for row in rows], ["true", "false"])
            self.assertEqual(rows[1]["group"], "")
            code_file = outdir / "study_prepare_code.py"
            self.assertTrue(code_file.exists())
            code_text = code_file.read_text(encoding="utf-8")
            self.assertIn("不包含中间调试过程", code_text)
            self.assertIn("PARAMS =", code_text)
            ns = {}
            exec(compile(code_text, str(code_file), "exec"), ns)
            self.assertIsNone(ns["PARAMS"]["sample_col"])
            self.assertEqual(ns["PARAMS"]["group_col"], "group")
            self.assertEqual(ns["PARAMS"]["include_groups"], ["control"])
            self.assertTrue(callable(ns["run_prepare"]))


if __name__ == "__main__":
    unittest.main()
