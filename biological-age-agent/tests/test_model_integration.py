"""A3 预测集成 —— 校验阻断、缺失填充计数、缺列不再 KeyError。

不依赖真实 pkl：用 fake scaler / model 替换全局状态。
"""

import numpy as np
import pandas as pd
import pytest

import app.model as model_module
from app.demo_constants import DEMO_CPG_NAMES
from app.errors import (
    ConfirmationRequiredError,
    InputValidationError,
    MissingCpgsError,
)
from app.model import predict_bio_age

CPGS = [f"chr1_{i}" for i in range(1, 11)]


class FakeScaler:
    def transform(self, values):
        return values


class FakeModel:
    def predict(self, values):
        return np.full(len(values), 40.0)


@pytest.fixture(autouse=True)
def fake_model(monkeypatch):
    monkeypatch.setattr(model_module, "scaler", FakeScaler())
    monkeypatch.setattr(model_module, "model", FakeModel())
    monkeypatch.setattr(model_module, "train_cpg_names", CPGS)
    monkeypatch.setattr(
        model_module,
        "train_features_mean",
        pd.Series([0.5] * len(CPGS), index=CPGS),
    )


def make_df(**overrides):
    data = {
        "SampleID": ["S1", "S2"],
        "Gender": ["女", "男"],
        "Chronological_Age": [45, 55],
        **{c: [0.5, 0.6] for c in CPGS},
    }
    data.update(overrides)
    return pd.DataFrame(data)


def issue_codes(exc: InputValidationError):
    return [i.code for i in exc.report.issues]


def test_valid_prediction_reports_quality():
    result = predict_bio_age(make_df(), fill_missing=True)
    assert list(result["Predicted_Age"]) == [40.0, 40.0]
    assert list(result["Imputed_CpGs"]) == [0, 0]
    assert list(result["Data_Quality"]) == ["A", "A"]
    assert list(result["CPG_Coverage"]) == [1.0, 1.0]


def test_missing_gender_raises_validation_error_not_keyerror():
    with pytest.raises(InputValidationError) as exc:
        predict_bio_age(make_df().drop(columns=["Gender"]))
    assert "MISSING_REQUIRED_COLUMN" in issue_codes(exc.value)


def test_missing_sample_id_raises_validation_error_not_keyerror():
    with pytest.raises(InputValidationError) as exc:
        predict_bio_age(make_df().drop(columns=["SampleID"]))
    assert "MISSING_REQUIRED_COLUMN" in issue_codes(exc.value)


def test_low_coverage_blocks():
    # 10 个位点只剩 4 个，覆盖率 40% < 50% 硬下限
    df = make_df().drop(columns=CPGS[4:])
    with pytest.raises(InputValidationError) as exc:
        predict_bio_age(df)
    assert "LOW_CPG_COVERAGE" in issue_codes(exc.value)


def test_partial_coverage_requires_confirmation():
    # 覆盖率 90%，不硬拦截，但需要用户确认均值填充
    df = make_df().drop(columns=[CPGS[0]])
    with pytest.raises(ConfirmationRequiredError) as exc:
        predict_bio_age(df)
    assert exc.value.report.confirmation is not None
    assert exc.value.report.confirmation.missing_cpg_count == 1

    result = predict_bio_age(df, fill_missing=True)
    assert list(result["Imputed_CpGs"]) == [1, 1]


def test_beta_percentage_blocks():
    df = make_df()
    df[CPGS[0]] = [50, 60]
    with pytest.raises(InputValidationError) as exc:
        predict_bio_age(df)
    assert "BETA_MAYBE_PERCENTAGE" in issue_codes(exc.value)


def test_fill_missing_true_reports_imputed_count():
    df = make_df().drop(columns=[CPGS[0]])
    result = predict_bio_age(df, fill_missing=True)
    assert list(result["Imputed_CpGs"]) == [1, 1]
    assert all(result["Data_Quality"] != "D")


def test_fill_missing_false_raises():
    df = make_df().drop(columns=[CPGS[0]])
    with pytest.raises(MissingCpgsError):
        predict_bio_age(df, fill_missing=False)


def test_nan_cell_is_counted_as_imputed():
    df = make_df()
    df.loc[0, CPGS[1]] = None
    result = predict_bio_age(df, fill_missing=True)
    assert list(result["Imputed_CpGs"]) == [1, 0]


def test_invalid_gender_value_blocks():
    with pytest.raises(InputValidationError) as exc:
        predict_bio_age(make_df(Gender=["女", "未知"]))
    assert "INVALID_GENDER" in issue_codes(exc.value)


def test_invalid_age_does_not_block_and_becomes_na():
    result = predict_bio_age(make_df(Chronological_Age=["abc", 55]))
    assert result["Chronological_Age"].iloc[0] == "N/A"
    assert result["Age_Gap"].iloc[0] == "N/A"


def test_gender_float_zero_one_accepted():
    result = predict_bio_age(make_df(Gender=[0.0, 1.0]))
    assert len(result) == 2


def make_demo_df():
    return pd.DataFrame({
        "SampleID": ["D1", "D2"],
        "Gender": ["女", "男"],
        "Chronological_Age": [40, 50],
        "Demo_Mode": [1, 1],
        **{c: [0.2, 0.8] for c in DEMO_CPG_NAMES},
    })


def test_demo_file_uses_synthetic_bundle():
    result = predict_bio_age(make_demo_df())
    assert result["Is_Demo"].all()
    assert result["Data_Quality"].eq("A").all()
    assert result["Imputed_CpGs"].eq(0).all()


def test_demo_mode_does_not_load_real_model(monkeypatch):
    def fail():
        raise AssertionError("real model must not load in demo mode")

    monkeypatch.setattr(model_module, "load_model", fail)
    result = predict_bio_age(make_demo_df())
    assert result["Is_Demo"].all()
