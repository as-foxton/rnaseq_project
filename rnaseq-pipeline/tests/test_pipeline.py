#!/usr/bin/env python3
"""
Test suite for RNA-seq pipeline analysis module.
Tests data loading, filtering, DE analysis, and figure generation.

Run with:  pytest tests/test_pipeline.py -v --tb=short
"""

import os
import sys
import pytest
import numpy as np
import pandas as pd
import tempfile
import shutil

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "analysis"))
from differential_expression import (
    load_counts,
    load_metadata,
    filter_low_counts,
    run_deseq2,
    plot_volcano,
    plot_ma,
    plot_pca,
    plot_heatmap,
    generate_report,
)

# ─────────────────────────────────────────────
# FIXTURES
# ─────────────────────────────────────────────

@pytest.fixture(scope="session")
def tmp_dir():
    """Temporary directory for test outputs, cleaned up after session."""
    d = tempfile.mkdtemp(prefix="rnaseq_test_")
    yield d
    shutil.rmtree(d)


@pytest.fixture(scope="session")
def simulated_counts():
    """Realistic negative-binomial count matrix (200 genes × 6 samples)."""
    np.random.seed(99)
    n_genes, n_ctrl, n_trt = 200, 3, 3
    genes   = [f"GENE_{i:04d}" for i in range(n_genes)]
    samples = [f"ctrl_{i+1}" for i in range(n_ctrl)] + [f"trt_{i+1}" for i in range(n_trt)]

    base    = np.random.lognormal(4.0, 1.5, size=n_genes).clip(10, 2000)
    disp    = 0.1 + 2.0 / np.sqrt(base)
    counts  = np.zeros((n_genes, n_ctrl + n_trt), dtype=int)

    for g in range(n_genes):
        mu_c = base[g]
        mu_t = mu_c * (4.0 if g < 20 else 0.25 if g < 40 else 1.0)
        for s in range(n_ctrl):
            p = 1 / (1 + disp[g] * mu_c); n = 1 / disp[g]
            counts[g, s] = np.random.negative_binomial(n, p)
        for s in range(n_trt):
            p = 1 / (1 + disp[g] * mu_t); n = 1 / disp[g]
            counts[g, n_ctrl + s] = np.random.negative_binomial(n, p)

    df = pd.DataFrame(counts, index=genes, columns=samples)
    df.index.name = "Geneid"
    df.insert(0, "Chr", "chr1"); df.insert(1, "Start", 1000)
    df.insert(2, "End",  5000);  df.insert(3, "Strand", "+")
    df.insert(4, "Length", 4000)
    return df


@pytest.fixture(scope="session")
def counts_file(tmp_dir, simulated_counts):
    """Write simulated counts to a temp TSV file."""
    path = os.path.join(tmp_dir, "counts.txt")
    simulated_counts.to_csv(path, sep="\t")
    return path


@pytest.fixture(scope="session")
def metadata_file(tmp_dir, simulated_counts):
    """Write matching metadata CSV."""
    samples = [c for c in simulated_counts.columns
               if c not in ("Chr","Start","End","Strand","Length")]
    conditions = ["control" if "ctrl" in s else "treated" for s in samples]
    meta = pd.DataFrame({"condition": conditions}, index=samples)
    meta.index.name = "sample"
    path = os.path.join(tmp_dir, "metadata.csv")
    meta.to_csv(path)
    return path


@pytest.fixture(scope="session")
def loaded_counts(counts_file):
    return load_counts(counts_file)


@pytest.fixture(scope="session")
def loaded_metadata(metadata_file):
    return load_metadata(metadata_file)


@pytest.fixture(scope="session")
def filtered_counts(loaded_counts):
    return filter_low_counts(loaded_counts, min_count=10)


@pytest.fixture(scope="session")
def deseq_results(filtered_counts, loaded_metadata):
    dds, results = run_deseq2(filtered_counts, loaded_metadata)
    return dds, results


# ─────────────────────────────────────────────
# TESTS: DATA LOADING
# ─────────────────────────────────────────────

class TestDataLoading:

    def test_load_counts_returns_dataframe(self, loaded_counts):
        assert isinstance(loaded_counts, pd.DataFrame), "load_counts must return a DataFrame"

    def test_load_counts_drops_meta_columns(self, loaded_counts):
        meta_cols = {"Chr", "Start", "End", "Strand", "Length"}
        overlap   = meta_cols & set(loaded_counts.columns)
        assert not overlap, f"Meta columns not dropped: {overlap}"

    def test_load_counts_all_integer(self, loaded_counts):
        assert (loaded_counts.dtypes == int).all(), "All count values must be integers"

    def test_load_counts_non_negative(self, loaded_counts):
        assert (loaded_counts >= 0).all().all(), "Counts must be non-negative"

    def test_load_counts_shape(self, loaded_counts):
        assert loaded_counts.shape == (200, 6), \
            f"Expected (200, 6), got {loaded_counts.shape}"

    def test_load_metadata_returns_dataframe(self, loaded_metadata):
        assert isinstance(loaded_metadata, pd.DataFrame)

    def test_load_metadata_has_condition(self, loaded_metadata):
        assert "condition" in loaded_metadata.columns

    def test_load_metadata_conditions(self, loaded_metadata):
        conds = set(loaded_metadata["condition"].unique())
        assert conds == {"control", "treated"}, f"Unexpected conditions: {conds}"

    def test_load_metadata_missing_condition_raises(self, tmp_dir):
        bad = pd.DataFrame({"batch": ["A","B"]}, index=["s1","s2"])
        path = os.path.join(tmp_dir, "bad_meta.csv")
        bad.to_csv(path)
        with pytest.raises(ValueError, match="condition"):
            load_metadata(path)

    def test_load_counts_file_not_found(self):
        with pytest.raises(Exception):
            load_counts("/nonexistent/path/counts.txt")


# ─────────────────────────────────────────────
# TESTS: FILTERING
# ─────────────────────────────────────────────

class TestFiltering:

    def test_filter_removes_zero_count_genes(self, loaded_counts):
        # Inject a zero-count gene
        df = loaded_counts.copy()
        df.loc["ZERO_GENE"] = 0
        filtered = filter_low_counts(df, min_count=10)
        assert "ZERO_GENE" not in filtered.index

    def test_filter_keeps_high_count_genes(self, loaded_counts):
        filtered = filter_low_counts(loaded_counts, min_count=10)
        totals = filtered.sum(axis=1)
        assert (totals >= 10).all(), "All remaining genes must pass threshold"

    def test_filter_result_smaller_than_input(self, loaded_counts):
        filtered = filter_low_counts(loaded_counts, min_count=10)
        assert len(filtered) <= len(loaded_counts)

    def test_filter_zero_threshold_keeps_all(self, loaded_counts):
        filtered = filter_low_counts(loaded_counts, min_count=0)
        assert len(filtered) == len(loaded_counts)

    def test_filter_high_threshold_removes_all(self, loaded_counts):
        filtered = filter_low_counts(loaded_counts, min_count=99_999_999)
        assert len(filtered) == 0


# ─────────────────────────────────────────────
# TESTS: DE ANALYSIS
# ─────────────────────────────────────────────

class TestDEAnalysis:

    def test_run_deseq2_returns_tuple(self, deseq_results):
        dds, results = deseq_results
        assert dds is not None
        assert isinstance(results, pd.DataFrame)

    def test_results_has_required_columns(self, deseq_results):
        _, results = deseq_results
        required = {"gene", "baseMean", "log2FoldChange", "pvalue", "padj", "regulation"}
        missing  = required - set(results.columns)
        assert not missing, f"Missing columns: {missing}"

    def test_regulation_column_valid_values(self, deseq_results):
        _, results = deseq_results
        valid = {"up", "down", "ns"}
        actual = set(results["regulation"].unique())
        assert actual.issubset(valid), f"Invalid regulation values: {actual - valid}"

    def test_padj_between_zero_and_one(self, deseq_results):
        _, results = deseq_results
        valid = results["padj"].dropna()
        assert (valid >= 0).all() and (valid <= 1).all(), "padj must be in [0, 1]"

    def test_basemean_non_negative(self, deseq_results):
        _, results = deseq_results
        assert (results["baseMean"] >= 0).all()

    def test_detects_true_de_genes(self, deseq_results):
        """Pipeline should detect at least some of the injected DE signal."""
        _, results = deseq_results
        n_sig = (results["regulation"] != "ns").sum()
        assert n_sig > 0, "Expected at least some significant DE genes"

    def test_upregulated_have_positive_lfc(self, deseq_results):
        _, results = deseq_results
        up = results[results["regulation"] == "up"]
        if len(up):
            assert (up["log2FoldChange"] > 0).all()

    def test_downregulated_have_negative_lfc(self, deseq_results):
        _, results = deseq_results
        down = results[results["regulation"] == "down"]
        if len(down):
            assert (down["log2FoldChange"] < 0).all()

    def test_results_gene_count_matches_input(self, deseq_results, filtered_counts):
        _, results = deseq_results
        assert len(results) == len(filtered_counts), \
            "Results should have one row per gene"


# ─────────────────────────────────────────────
# TESTS: FIGURE GENERATION
# ─────────────────────────────────────────────

class TestFigures:

    @pytest.fixture(autouse=True)
    def fig_dir(self, tmp_dir):
        d = os.path.join(tmp_dir, "figures")
        os.makedirs(d, exist_ok=True)
        return d

    def test_volcano_plot_created(self, deseq_results, tmp_dir):
        _, results = deseq_results
        fig_dir = os.path.join(tmp_dir, "figures")
        plot_volcano(results, fig_dir)
        assert os.path.exists(os.path.join(fig_dir, "volcano_plot.png"))

    def test_ma_plot_created(self, deseq_results, tmp_dir):
        _, results = deseq_results
        fig_dir = os.path.join(tmp_dir, "figures")
        plot_ma(results, fig_dir)
        assert os.path.exists(os.path.join(fig_dir, "ma_plot.png"))

    def test_pca_plot_created(self, deseq_results, tmp_dir):
        dds, _ = deseq_results
        fig_dir = os.path.join(tmp_dir, "figures")
        plot_pca(dds, fig_dir)
        assert os.path.exists(os.path.join(fig_dir, "pca_plot.png"))

    def test_heatmap_created(self, deseq_results, tmp_dir):
        dds, results = deseq_results
        fig_dir = os.path.join(tmp_dir, "figures")
        plot_heatmap(dds, results, fig_dir)
        assert os.path.exists(os.path.join(fig_dir, "heatmap.png"))

    def test_volcano_file_has_content(self, deseq_results, tmp_dir):
        _, results = deseq_results
        fig_dir = os.path.join(tmp_dir, "figures")
        plot_volcano(results, fig_dir)
        path = os.path.join(fig_dir, "volcano_plot.png")
        assert os.path.getsize(path) > 10_000, "PNG file looks too small"


# ─────────────────────────────────────────────
# TESTS: HTML REPORT
# ─────────────────────────────────────────────

class TestReport:

    def test_report_created(self, deseq_results, tmp_dir):
        _, results = deseq_results
        generate_report(results, tmp_dir)
        assert os.path.exists(os.path.join(tmp_dir, "de_analysis_report.html"))

    def test_report_contains_key_sections(self, deseq_results, tmp_dir):
        _, results = deseq_results
        generate_report(results, tmp_dir)
        with open(os.path.join(tmp_dir, "de_analysis_report.html")) as f:
            content = f.read()
        for section in ["Volcano Plot", "PCA", "Heatmap", "Summary"]:
            assert section in content, f"Report missing section: {section}"

    def test_report_shows_correct_counts(self, deseq_results, tmp_dir):
        _, results = deseq_results
        generate_report(results, tmp_dir)
        with open(os.path.join(tmp_dir, "de_analysis_report.html")) as f:
            content = f.read()
        n_up = str((results["regulation"] == "up").sum())
        assert n_up in content, "Report should show correct upregulated count"
