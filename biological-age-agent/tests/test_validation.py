"""A2 输入校验 —— 6 类规则与 DataQuality 汇总。"""

import pandas as pd
import pytest

from app.validation import IssueCode, validate_methylation_input

CPGS = ["chr1_1", "chr1_2", "chr1_3"]


def make_df(**overrides):
    data = {
        "SampleID": ["S1", "S2"],
        "Gender": ["女", "男"],
        "Chronological_Age": [40, 50],
        **{c: [0.5, 0.6] for c in CPGS},
    }
    data.update(overrides)
    return pd.DataFrame(data)


def codes(report):
    return [issue.code for issue in report.issues]


def test_valid_data_grade_a():
    report = validate_methylation_input(make_df(), CPGS)
    assert report.has_errors is False
    assert report.quality.grade == "A"
    assert report.quality.cpg_coverage == 1.0
    assert report.quality.imputed_count == 0
    assert report.quality.block_prediction is False
    assert report.quality.requires_confirmation is False
    assert report.confirmation is None


def test_missing_gender_column_blocks():
    report = validate_methylation_input(make_df().drop(columns=["Gender"]), CPGS)
    assert IssueCode.MISSING_REQUIRED_COLUMN in codes(report)
    assert report.quality.block_prediction is True


def test_missing_sample_id_column_blocks():
    report = validate_methylation_input(make_df().drop(columns=["SampleID"]), CPGS)
    assert IssueCode.MISSING_REQUIRED_COLUMN in codes(report)
    assert report.quality.block_prediction is True


def test_low_cpg_coverage_blocks():
    df = make_df().drop(columns=["chr1_2", "chr1_3"])
    report = validate_methylation_input(df, CPGS)
    assert IssueCode.LOW_CPG_COVERAGE in codes(report)
    assert report.quality.block_prediction is True
    assert report.quality.requires_confirmation is False
    assert report.quality.missing_cpg_count == 2
    # 2 个缺失列 × 2 个样本
    assert report.quality.imputed_count == 4


def test_partial_coverage_warns_and_requires_confirmation():
    df = make_df().drop(columns=["chr1_3"])
    report = validate_methylation_input(df, CPGS)
    assert IssueCode.PARTIAL_CPG_COVERAGE in codes(report)
    assert report.has_errors is False
    assert report.quality.block_prediction is False
    assert report.quality.requires_confirmation is True
    assert report.confirmation is not None
    assert report.confirmation.missing_cpg_count == 1
    assert "fill_with_mean" in report.confirmation.options


def test_beta_percentage_warns_and_blocks():
    df = make_df()
    df["chr1_1"] = [50, 60]
    report = validate_methylation_input(df, CPGS)
    assert IssueCode.BETA_MAYBE_PERCENTAGE in codes(report)
    assert report.has_errors is False
    # 疑似百分比时不产生预测，要求用户确认/换算
    assert report.quality.block_prediction is True
    assert report.quality.requires_confirmation is False


def test_beta_negative_blocks():
    df = make_df()
    df["chr1_1"] = [-0.1, 0.5]
    report = validate_methylation_input(df, CPGS)
    assert IssueCode.BETA_OUT_OF_RANGE in codes(report)
    assert report.quality.block_prediction is True


def test_non_numeric_cpg_blocks():
    df = make_df()
    df["chr1_1"] = ["bad", 0.5]
    report = validate_methylation_input(df, CPGS)
    assert IssueCode.NON_NUMERIC_CPG in codes(report)
    assert report.has_errors is True


def test_high_missing_rate_warns():
    df = make_df()
    df.loc[0, "chr1_1"] = None
    df.loc[0, "chr1_2"] = None
    report = validate_methylation_input(df, CPGS)
    assert IssueCode.HIGH_MISSING_RATE in codes(report)
    assert report.quality.nan_ratio > 0.2


def test_imputed_count_includes_missing_columns_and_nan_cells():
    df = make_df().drop(columns=["chr1_3"])
    df.loc[0, "chr1_1"] = None
    report = validate_methylation_input(df, CPGS)
    # 缺失列 1 × 2 个样本 + 1 个 NaN 单元格
    assert report.quality.imputed_count == 3


def test_duplicate_sample_id_blocks():
    report = validate_methylation_input(make_df(SampleID=["S1", "S1"]), CPGS)
    assert IssueCode.DUPLICATE_SAMPLE_ID in codes(report)
    assert report.quality.duplicate_sample_count == 1


def test_invalid_gender_blocks():
    report = validate_methylation_input(make_df(Gender=["女", "未知"]), CPGS)
    assert IssueCode.INVALID_GENDER in codes(report)
    assert report.quality.block_prediction is True


def test_gender_float_zero_one_is_accepted():
    report = validate_methylation_input(make_df(Gender=[0.0, 1.0]), CPGS)
    assert IssueCode.INVALID_GENDER not in codes(report)


def test_invalid_age_warns_without_blocking():
    report = validate_methylation_input(
        make_df(Chronological_Age=["abc", 50]), CPGS
    )
    assert IssueCode.INVALID_CHRONOLOGICAL_AGE in codes(report)
    assert report.has_errors is False


def test_empty_dataframe_blocks():
    report = validate_methylation_input(pd.DataFrame(), CPGS)
    assert IssueCode.EMPTY_DATAFRAME in codes(report)
    assert report.quality.block_prediction is True


def test_to_dict_serializes_severity_as_string():
    report = validate_methylation_input(make_df(Gender=["女", "未知"]), CPGS)
    data = report.to_dict()
    assert data["quality"]["block_prediction"] is True
    assert all(isinstance(issue["severity"], str) for issue in data["issues"])
