import argparse
import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from manifest_generator import build_df, fastq_row, handle_duplicates

# ─────────────────────────────────────────────
# Fixtures
# ─────────────────────────────────────────────

FASTQ_EXT = (".fastq", ".fq", ".fastq.gz", ".fq.gz")

R1_PATTERN = re.compile(r"(?:_R?1)(?:_[\w]+)?$")
R2_PATTERN = re.compile(r"(?:_R?2)(?:_[\w]+)?$")

TEST_DIR = Path("test_dir")

SHORT_R1 = TEST_DIR / "sampleA_R1.fastq.gz"
SHORT_R2 = TEST_DIR / "sampleA_R2.fastq.gz"
SHORT_R1_S2 = TEST_DIR / "sampleB_R1.fastq.gz"
SHORT_R2_S2 = TEST_DIR / "sampleB_R2.fastq.gz"

LONG_1 = TEST_DIR / "sampleA.fastq.gz"
LONG_2 = TEST_DIR / "sampleB.fastq.gz"

HYBRID_R1 = TEST_DIR / "sampleA_R1.fastq.gz"
HYBRID_R2 = TEST_DIR / "sampleA_R2.fastq.gz"
HYBRID_LONG = TEST_DIR / "sampleA_long.fastq.gz"


@pytest.fixture
def short_df():
    return pd.DataFrame(
        {
            "ID": ["sample_1", "sample_1", "sample_2", "sample_2"],
            "R1": [SHORT_R1, None, SHORT_R1_S2, None],
            "R2": [None, SHORT_R2, None, SHORT_R2_S2],
        }
    )


@pytest.fixture
def long_df():
    return pd.DataFrame(
        {
            "ID": ["sample_1", "sample_2"],
            "long_fastq": [LONG_1, LONG_2],
            "genome_size": [pd.NA, pd.NA],
        }
    )


@pytest.fixture
def hybrid_df():
    return pd.DataFrame(
        {
            "ID": ["sample_1", "sample_1", "sample_1"],
            "R1": [HYBRID_R1, None, None],
            "R2": [None, HYBRID_R2, None],
            "long_fastq": [None, None, HYBRID_LONG],
            "genome_size": [pd.NA, pd.NA, pd.NA],
        }
    )


# ─────────────────────────────────────────────
# Fastq class
# ─────────────────────────────────────────────


class TestFastqRow:
    @pytest.mark.parametrize(
        "path, read_type, sample_id",
        [
            (SHORT_R1, "R1", "sampleA"),
            (SHORT_R2, "R2", "sampleA"),
            (LONG_1, "long_fastq", "sampleA"),
            (SHORT_R1_S2, "R1", "sampleB"),
        ],
    )
    def test_short_mode(self, path, read_type, sample_id):
        assert fastq_row(path, "short") == {"ID": sample_id, read_type: str(path)}

    def test_long_mode(self):
        assert fastq_row(LONG_2, "long") == {"ID": "sampleB", "long_fastq": str(LONG_2)}

    def test_long_mode_ignores_read_suffix(self):
        row = fastq_row("barcode_1.fastq.gz", "long")
        assert row == {"ID": "barcode_1", "long_fastq": "barcode_1.fastq.gz"}

    def test_hybrid_keeps_given_id(self):
        row = fastq_row(HYBRID_R1, "hybrid", "sample_1")
        assert row == {"ID": "sample_1", "R1": str(HYBRID_R1)}

    def test_build_df_columns(self):
        args = argparse.Namespace(mode="hybrid", custom_ext=None, genome_size=False)
        df = build_df(args, [("sample_1", HYBRID_R1)])
        assert list(df.columns) == ["ID", "R1", "R2", "long_fastq", "genome_size"]


# ─────────────────────────────────────────────
# ManifestParser — duplicate detection
# ─────────────────────────────────────────────


class TestManifestParserDuplicateDetection:
    def test_no_duplicates_long(self, long_df):
        assert len(handle_duplicates(long_df, "long", "error")) == 2

    def test_no_duplicates_short(self, short_df):
        assert len(handle_duplicates(short_df, "short", "error")) == 2

    def test_no_duplicates_hybrid(self, hybrid_df):
        assert len(handle_duplicates(hybrid_df, "hybrid", "error")) == 1

    def test_detects_duplicate_long(self):
        df = pd.DataFrame(
            {
                "ID": ["sample_1", "sample_1"],
                "long_fastq": [LONG_1, LONG_1],
                "genome_size": [pd.NA, pd.NA],
            }
        )
        result = handle_duplicates(df, "long", "warn")
        assert len(result) == 2
        assert result["ID"].to_list() == ["sample_1", "sample_1"]
        assert result["long_fastq"].to_list() == [LONG_1, LONG_1]

    def test_detects_duplicate_short(self):
        df = pd.DataFrame(
            {
                "ID": ["sample_1", "sample_1", "sample_1"],
                "R1": [SHORT_R1, SHORT_R1, None],
                "R2": [None, None, SHORT_R2],
            }
        )
        result = handle_duplicates(df, "short", "warn")
        assert len(result) == 2
        assert result["ID"].to_list() == ["sample_1", "sample_1"]
        assert result["R1"].to_list() == [SHORT_R1, SHORT_R1]
        assert result["R2"].to_list() == [SHORT_R2, SHORT_R2]

# ─────────────────────────────────────────────
# ManifestParser — handle_duplicates methods
# ─────────────────────────────────────────────


class TestManifestParserHandleDuplicates:
    def test_error_exits_on_duplicate(self):
        df = pd.DataFrame(
            {
                "ID": ["sample_1", "sample_1", "sample_1"],
                "long_fastq": [LONG_1, LONG_1, LONG_1],
                "genome_size": [pd.NA, pd.NA, pd.NA],
            }
        )
        with pytest.raises(SystemExit):
            handle_duplicates(df, "short", "error")

    def test_drop_deduplicates(self, short_df):
        dup_df = pd.concat([short_df, short_df])
        result = handle_duplicates(dup_df, "short", "drop")
        assert result["ID"].duplicated().sum() == 0

    def test_no_duplicate_short_collapses(self, short_df):
        result = handle_duplicates(short_df, "short", "error")
        assert "sample_1" in result["ID"].values
        assert list(result.columns) == ["ID", "R1", "R2"]

    def test_no_duplicate_long_collapses(self, long_df):
        result = handle_duplicates(long_df, "long", "error")
        assert len(result) == 2

    def test_no_duplicate_hybrid_collapses(self, hybrid_df):
        result = handle_duplicates(hybrid_df, "hybrid", "error")
        assert "sample_1" in result["ID"].values


# ─────────────────────────────────────────────
# main() — mode x input source combinations
# ─────────────────────────────────────────────


class TestInputOptions:
    def run_manifest(self, tmp_path, extra_args):
        cmd = [
                "python",
                "manifest_generator.py",
                "--outdir",
                str(tmp_path),
                "--name",
                "manifest.csv",
                *extra_args,
            ]
        result = subprocess.run(cmd, capture_output=True, text=True)
        assert result.returncode == 0, f"STDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
        return pd.read_csv(tmp_path / "manifest.csv")

    def assert_manifest(self, manifest, expected_columns, expected_ids):
        assert manifest.columns.tolist() == expected_columns
        assert len(manifest) == len(expected_ids)
        assert set(manifest["ID"]) == set(expected_ids)

    def test_short_from_dir(self, tmp_path):
        for name in ["sampleA_R1.fastq.gz", "sampleA_R2.fastq.gz", "sampleB_R1.fastq.gz", "sampleB_R2.fastq.gz"]:
            (tmp_path / name).touch()

        manifest = self.run_manifest(tmp_path, ["--from_dir", str(tmp_path), "--mode", "short"])
        self.assert_manifest(manifest, ["ID", "R1", "R2"], ["sampleA", "sampleB"])

    def test_short_from_dir_recursive(self, tmp_path):
        sub = tmp_path / "subdir"
        sub.mkdir()
        for name in ["sampleA_R1.fastq.gz", "sampleA_R2.fastq.gz", "sampleB_R1.fastq.gz", "sampleB_R2.fastq.gz"]:
            (sub / name).touch()
        for name in ["sampleC_R1.fastq.gz", "sampleC_R2.fastq.gz"]:
            (tmp_path / name).touch()

        manifest = self.run_manifest(
            tmp_path, ["--from_dir_recursive", str(tmp_path), "--max_depth", "1", "--mode", "short"]
        )
        self.assert_manifest(manifest, ["ID", "R1", "R2"], ["sampleA", "sampleB", "sampleC"])

    def test_long_from_dir(self, tmp_path):
        for name in ["sampleA.fastq.gz", "sampleB.fastq.gz"]:
            (tmp_path / name).touch()

        manifest = self.run_manifest(tmp_path, ["--from_dir", str(tmp_path), "--mode", "long"])
        self.assert_manifest(manifest, ["ID", "long_fastq", "genome_size"], ["sampleA", "sampleB"])

    def test_long_from_dir_recursive(self, tmp_path):
        sub = tmp_path / "subdir"
        sub.mkdir()
        for name in ["sampleA.fastq.gz", "sampleB.fastq.gz"]:
            (sub / name).touch()
        for name in ["sampleC.fastq.gz"]:
            (tmp_path / name).touch()

        manifest = self.run_manifest(
            tmp_path, ["--from_dir_recursive", str(tmp_path), "--max_depth", "1", "--mode", "long"]
        )
        self.assert_manifest(manifest, ["ID", "long_fastq", "genome_size"], ["sampleA", "sampleB", "sampleC"])

    def test_short_from_paths(self, tmp_path):
        for name in ["sampleA_R1.fastq.gz", "sampleA_R2.fastq.gz", "sampleB_R1.fastq.gz", "sampleB_R2.fastq.gz"]:
            (tmp_path / name).touch()

        paths_file = tmp_path / "paths.txt"
        paths_file.write_text(
            "\n".join(
                str(tmp_path / name)
                for name in [
                    "sampleA_R1.fastq.gz",
                    "sampleA_R2.fastq.gz",
                    "sampleB_R1.fastq.gz",
                    "sampleB_R2.fastq.gz",
                ]
            )
        )

        manifest = self.run_manifest(tmp_path, ["--from_paths", str(paths_file), "--mode", "short"])
        self.assert_manifest(manifest, ["ID", "R1", "R2"], ["sampleA", "sampleB"])

    def test_long_from_paths(self, tmp_path):
        for name in ["sampleA.fastq.gz", "sampleB.fastq.gz"]:
            (tmp_path / name).touch()

        paths_file = tmp_path / "paths.txt"
        paths_file.write_text("sampleA.fastq.gz\n" "sampleB.fastq.gz")

        manifest = self.run_manifest(tmp_path, ["--from_paths", str(paths_file), "--mode", "long"])
        self.assert_manifest(manifest, ["ID", "long_fastq", "genome_size"], ["sampleA", "sampleB"])

    def test_hybrid_from_paths_id(self, tmp_path):
        for name in [
            "sampleA_R1.fastq.gz",
            "sampleA_R2.fastq.gz",
            "sampleA_long.fastq.gz",
            "sampleB_R1.fastq.gz",
            "sampleB_R2.fastq.gz",
            "sampleB_long.fastq.gz",
        ]:
            (tmp_path / name).touch()

        paths_file = tmp_path / "paths.txt"
        paths_file.write_text(
            "ID,path\n"
            f"sampleA,{tmp_path}/sampleA_R1.fastq.gz\n"
            f"sampleA,{tmp_path}/sampleA_R2.fastq.gz\n"
            f"sampleA,{tmp_path}/sampleA_long.fastq.gz\n"
            f"sampleB,{tmp_path}/sampleB_R1.fastq.gz\n"
            f"sampleB,{tmp_path}/sampleB_R2.fastq.gz\n"
            f"sampleB,{tmp_path}/sampleB_long.fastq.gz\n"
        )

        manifest = self.run_manifest(tmp_path, ["--mode", "hybrid", "--from_paths_id", str(paths_file)])
        self.assert_manifest(manifest, ["ID", "R1", "R2", "long_fastq", "genome_size"], ["sampleA", "sampleB"])

    def test_custom_from_dir(self, tmp_path):
        (tmp_path / "sampleA.gff3").touch()
        manifest = self.run_manifest(tmp_path, ["--from_dir", str(tmp_path), "--mode", "custom", "-c", ".gff3"])
        self.assert_manifest(manifest, ["ID", "gff3"], ["sampleA"])

    def test_join(self, tmp_path):
        (tmp_path / "a.csv").write_text("ID,fasta\nsampleA,a.fasta\n")
        (tmp_path / "b.csv").write_text("ID,gff3\nsampleA,a.gff3\n")
        manifest = self.run_manifest(
            tmp_path, ["--mode", "join", "--manifests", str(tmp_path / "a.csv"), str(tmp_path / "b.csv")]
        )
        self.assert_manifest(manifest, ["ID", "fasta", "gff3"], ["sampleA"])

    # TODO Need to mock the lgre tool to output a genome size (probably with a fake file fixture)
    # def test_genome_size_prediction(self, tmp_path):
    #     manifest = self.run_manifest(
    #         tmp_path, ["--mode", "long", "--from_dir", "testing/", "--genome_size", "--threads", "4"]
    #     )
    #     self.assert_manifest(manifest, ["ID", "long_fastq", "genome_size"], ["SRR38429962"])
    #     df = pd.read_csv(tmp_path / "manifest.csv")
    #     assert int(df.loc[0, "genome_size"]) >= 4400000
