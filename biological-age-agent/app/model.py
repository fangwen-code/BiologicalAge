"""
模型加载与预测逻辑模块。

封装甲基化数据的验证、预处理和生物学年龄预测流程。

A3 改动：
- 预测前调用 app.validation.validate_methylation_input；
- 阻断级问题抛 InputValidationError（携带结构化 ValidationReport）；
- 不再静默填充：结果中返回 Imputed_CpGs / CPG_Coverage / Data_Quality；
- 缺列不再抛 KeyError；Gender 支持大小写、空格、0/1 字符串与浮点 0.0/1.0。
"""

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Tuple

import joblib
import numpy as np
import pandas as pd

from app.demo_constants import DEMO_CPG_NAMES
from app.errors import (
    CgPrefixError,
    ConfirmationRequiredError,
    CpgFormatError,
    DuplicateSampleError,
    GenderError,
    InputValidationError,
    MissingCpgsError,
    ModelCompatibilityError,
    ModelLoadError,
)
from app.validation import validate_methylation_input

# --------------------------------------------------------------------------
# 路径
# --------------------------------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent
MODEL_PATH = BASE_DIR / "model" / "bio_age_prediction_model.pkl"

# --------------------------------------------------------------------------
# 全局模型状态
# --------------------------------------------------------------------------

scaler: Any = None
model: Any = None
train_cpg_names: List[str] = []
train_features_mean: pd.Series = pd.Series(dtype=float)


@dataclass
class ModelBundle:
    """一套可预测的模型资产：真实模型或合成演示模型。"""

    model: Any
    scaler: Any
    train_cpg_names: List[str]
    train_features_mean: pd.Series
    is_demo: bool = False

# --------------------------------------------------------------------------
# 常量
# --------------------------------------------------------------------------

CHR_POS_PATTERN: re.Pattern = re.compile(r"^chr[0-9XYM]+_\d+$")

# 统一小写/去空格后再查表；保留原有用例，避免外部直接使用 GENDER_MAP 时行为变化。
GENDER_MAP: Dict[Any, int] = {
    "女": 0, "男": 1,
    0: 0, 1: 1,
    "female": 0, "male": 1, "f": 0, "m": 1,
    "Female": 0, "Male": 1, "F": 0, "M": 1,
    "0": 0, "1": 1,
}


# --------------------------------------------------------------------------
# 模型加载
# --------------------------------------------------------------------------

def load_model() -> None:
    """加载模型包（含 model、scaler、CpG 位点名称、训练集均值）。"""
    global scaler, model, train_cpg_names, train_features_mean

    if scaler is not None:
        return

    if not MODEL_PATH.exists():
        raise ModelLoadError(f"Model file not found: {MODEL_PATH}")

    try:
        pkg = joblib.load(MODEL_PATH)
        model = pkg["model"]
        scaler = pkg["scaler"]
        train_cpg_names = list(pkg["train_cpg_names"])
        raw_mean = pkg["train_features_mean"]
        train_features_mean = raw_mean.iloc[:len(train_cpg_names)]
        train_features_mean.index = train_cpg_names
        print(f"Model loaded. Features: {len(train_cpg_names)} CpGs")
    except Exception as e:
        # 避免半加载状态：失败后重置全局，后续请求会重新尝试或返回 503
        scaler = None
        model = None
        train_cpg_names = []
        train_features_mean = pd.Series(dtype=float)
        raise ModelCompatibilityError(f"Failed to load model: {str(e)}")


def _real_bundle() -> ModelBundle:
    """用已加载的全局模型状态构建真实模型资产。"""
    return ModelBundle(
        model=model,
        scaler=scaler,
        train_cpg_names=list(train_cpg_names),
        train_features_mean=train_features_mean,
        is_demo=False,
    )


def _build_demo_bundle() -> ModelBundle:
    """构建合成演示模型。

    只使用占位 CpG 和合成数据，不读取真实模型特征集；
    让 Demo 文件能完整跑通校验→预测→报告，同时不泄露真实位点。
    """
    from sklearn.linear_model import ElasticNet
    from sklearn.preprocessing import StandardScaler

    rng = np.random.RandomState(42)
    n_samples = 200
    n_cpgs = len(DEMO_CPG_NAMES)
    X = rng.uniform(0.1, 0.9, size=(n_samples, n_cpgs))
    gender = rng.randint(0, 2, size=n_samples).astype(float)
    # 与真实模型一致：CpG + Gender 一起进入 scaler/model
    X_full = np.column_stack([X, gender])
    y = (
        30.0
        + 50.0 * X[:, 0]
        + 3.0 * gender
        + rng.normal(0, 2.0, n_samples)
    )

    scaler = StandardScaler().fit(X_full)
    demo_model = ElasticNet(alpha=0.1, random_state=42).fit(
        scaler.transform(X_full), y
    )
    mean = pd.Series(X.mean(axis=0), index=DEMO_CPG_NAMES)
    return ModelBundle(
        model=demo_model,
        scaler=scaler,
        train_cpg_names=list(DEMO_CPG_NAMES),
        train_features_mean=mean,
        is_demo=True,
    )


_demo_bundle: ModelBundle | None = None


def get_demo_bundle() -> ModelBundle:
    """懒加载合成演示模型；进程内缓存。"""
    global _demo_bundle
    if _demo_bundle is None:
        _demo_bundle = _build_demo_bundle()
    return _demo_bundle


def _is_demo_df(df: pd.DataFrame | None) -> bool:
    """识别 Demo 文件：必须有 Demo_Mode=1 且包含占位 CpG 列。"""
    if df is None or "Demo_Mode" not in df.columns:
        return False
    if not any(c in df.columns for c in DEMO_CPG_NAMES):
        return False
    mode = pd.to_numeric(df["Demo_Mode"], errors="coerce")
    return bool((mode == 1).any())


# --------------------------------------------------------------------------
# 数据校验
# --------------------------------------------------------------------------

def _detect_cpg_columns(df: pd.DataFrame) -> List[str]:
    """检测 DataFrame 中的 CpG 位点列（hg38 chr_pos 格式）。

    Raises:
        CpgFormatError: 未检测到有效 CpG 列。
        CgPrefixError: 检测到 cg 开头的列。
    """
    chr_pos_cols = [
        col for col in df.columns
        if bool(CHR_POS_PATTERN.match(str(col)))
    ]
    cg_cols = [
        col for col in df.columns
        if isinstance(col, str) and col.startswith("cg")
    ]

    if len(chr_pos_cols) == 0 and len(cg_cols) == 0:
        raise CpgFormatError(
            "Cannot detect valid CpG columns! "
            "Format must be hg38 chr_pos (e.g., chr1_1234). "
            "Download the demo file (synthetic demo model) for reference."
        )
    if len(cg_cols) > 0:
        raise CgPrefixError(
            f"Found {len(cg_cols)} CpGs with 'cg' prefix. "
            "Must convert to hg38 chr_pos format before prediction."
        )
    return chr_pos_cols


def _fill_missing_cpgs(
    df: pd.DataFrame,
    chr_pos_cols: List[str],
    fill_missing: bool,
    bundle: ModelBundle,
) -> pd.DataFrame:
    """处理缺失的 CpG 位点。

    Raises:
        MissingCpgsError: fill_missing=False 且存在缺失时。
    """
    missing = [
        cpg for cpg in bundle.train_cpg_names
        if cpg not in chr_pos_cols
    ]

    if len(missing) == 0:
        return df

    if fill_missing:
        print(f"Missing {len(missing)} CpG sites, filling with means.")
        fill_data = {
            cpg: bundle.train_features_mean[cpg] for cpg in missing
        }
        fill_df = pd.DataFrame(fill_data, index=df.index)
        return pd.concat([df, fill_df], axis=1)

    # 不输出具体位点名：模型特征集属于模型资产，避免通过错误信息泄露。
    raise MissingCpgsError(
        f"Missing {len(missing)} required CpG sites "
        "(fill_missing=False). Enable mean imputation or upload a more complete dataset."
    )


def _normalize_gender(value: Any) -> Any:
    """把 Gender 统一成查表键：小写、去空格、0.0/1.0 转 int。"""
    if pd.isna(value):
        return value
    if isinstance(value, str):
        return value.strip().lower()
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if float(value).is_integer() and int(value) in (0, 1):
            return int(value)
    return value


def _validate_gender(df: pd.DataFrame) -> pd.DataFrame:
    """校验并映射性别列。

    Raises:
        GenderError: 缺列或存在无法识别的性别值。
    """
    if "Gender" not in df.columns:
        raise GenderError(
            "Missing Gender column. "
            "Support: 女/男, 0/1, Female/Male, F/M"
        )

    normalized = df["Gender"].map(_normalize_gender)
    unknown = normalized[~normalized.isin(GENDER_MAP.keys())]
    if len(unknown) > 0:
        raise GenderError(
            f"Unrecognized Gender values: {unknown.unique().tolist()}. "
            "Support: 女/男, 0/1, Female/Male, F/M"
        )

    df = df.copy()
    df["Gender"] = normalized.map(GENDER_MAP)
    return df


# --------------------------------------------------------------------------
# 风险分级
# --------------------------------------------------------------------------

def _classify_risk(age_acc: float) -> Tuple[str, str]:
    """根据年龄加速值进行风险分级。"""
    if pd.isna(age_acc):
        return "N/A", "Cannot evaluate without chronological age."

    if age_acc < 0:
        return (
            "lower risk",
            "Aging pace is slower than peers. "
            "Keep current healthy lifestyle.",
        )
    elif age_acc <= 5:
        return (
            "medium risk",
            "Aging pace slightly higher than peers. "
            "Regular checkups recommended.",
        )
    else:
        return (
            "higher risk",
            "Aging pace significantly higher than peers. "
            "Consult a doctor for targeted intervention.",
        )


# --------------------------------------------------------------------------
# 主预测函数
# --------------------------------------------------------------------------

def predict_bio_age(
    df: pd.DataFrame,
    fill_missing: bool | None = None,
) -> pd.DataFrame:
    """预测生物学年龄。

    完整流程：格式检测 → 结构化校验 → （必要时）用户确认 → CpG 缺失填充 →
    性别映射 → 标准化 → 预测 → 风险分级。

    Args:
        df: 甲基化数据（含 SampleID、CpG 位点、Gender）。
        fill_missing:
            None  表示尚未确认；存在未检出位点或空值时抛
                  ConfirmationRequiredError，由上层询问用户；
            True  表示用户确认使用训练集均值填充；
            False 表示严格模式，存在缺失直接报错。

    当输入包含 Demo_Mode=1 且使用占位 CpG 列时，自动切换到合成演示模型，
    不加载也不暴露真实模型特征集。

    Returns:
        包含预测结果与数据质量列的 DataFrame。

    Raises:
        InputValidationError: 输入未通过校验（缺列、覆盖率过低、Beta 越界等）。
        ConfirmationRequiredError: 需要用户确认是否均值填充。
        MissingCpgsError: fill_missing=False 且存在缺失。
        ModelLoadError / ModelCompatibilityError: 模型不可用。
    """
    if _is_demo_df(df):
        bundle = get_demo_bundle()
    else:
        load_model()
        bundle = _real_bundle()

    if df is None or len(df) == 0:
        report = validate_methylation_input(df, bundle.train_cpg_names)
        raise InputValidationError(report)

    # 先保留原有的“格式错误”专用提示（无 CpG 列 / cg 前缀）
    chr_pos_cols = _detect_cpg_columns(df)

    report = validate_methylation_input(df, bundle.train_cpg_names)
    if report.quality.block_prediction:
        raise InputValidationError(report)

    if report.quality.requires_confirmation and fill_missing is None:
        raise ConfirmationRequiredError(report)

    if fill_missing is False and report.quality.imputed_count > 0:
        raise MissingCpgsError(
            f"缺少 {report.quality.missing_cpg_count} 个 CpG 列或 "
            f"{report.quality.imputed_count} 个缺失值"
            "（fill_missing=False）。请启用均值填充或上传更完整的数据。"
        )

    missing_cols = [
        c for c in bundle.train_cpg_names if c not in df.columns
    ]
    present_cols = [
        c for c in bundle.train_cpg_names if c in df.columns
    ]

    if present_cols:
        imputed_per_sample = (
            df[present_cols].isna().sum(axis=1) + len(missing_cols)
        )
    else:
        imputed_per_sample = pd.Series(
            len(missing_cols), index=df.index, dtype="int64"
        )

    # None 且无需确认时，允许对少量缺失自动填充（覆盖率 >= 95% 或空值 <= 5%）。
    do_fill = (
        bool(fill_missing)
        if fill_missing is not None
        else report.quality.imputed_count > 0
    )

    df = _fill_missing_cpgs(df, chr_pos_cols, do_fill, bundle)

    if df["SampleID"].duplicated().any():
        raise DuplicateSampleError("Duplicate SampleID found.")

    df = _validate_gender(df)

    input_cols = bundle.train_cpg_names + ["Gender"]
    data = df[input_cols].copy()
    data = data.fillna(bundle.train_features_mean)

    if data.isnull().any().any():
        null_cols = data.columns[data.isnull().any()].tolist()
        raise ValueError(f"Cannot fill missing values for: {null_cols}")

    try:
        data_scaled = bundle.scaler.transform(data.values)
        predicted = bundle.model.predict(data_scaled)
    except Exception as e:
        if "scalar arrays" in str(e) or "InconsistentVersion" in str(e):
            raise ModelCompatibilityError(f"Model compatibility error: {str(e)}")
        raise

    if "Chronological_Age" in df.columns:
        chronological = pd.to_numeric(
            df["Chronological_Age"], errors="coerce"
        )
        chronological = chronological.where(
            (chronological >= 0) & (chronological <= 120)
        )
    else:
        chronological = pd.Series([pd.NA] * len(df), index=df.index)

    results = []
    for i in range(len(df)):
        age_acc = (
            predicted[i] - chronological.iloc[i]
            if pd.notna(chronological.iloc[i])
            else float("nan")
        )
        risk, suggestion = _classify_risk(age_acc)
        results.append({
            "Sample_ID": df["SampleID"].iloc[i],
            "Chronological_Age": (
                chronological.iloc[i]
                if pd.notna(chronological.iloc[i])
                else "N/A"
            ),
            "Predicted_Age": round(predicted[i], 1),
            "Age_Gap": round(age_acc, 1) if pd.notna(age_acc) else "N/A",
            "Risk_Level": risk,
            "Clinical_Suggestion": suggestion,
            "Imputed_CpGs": int(imputed_per_sample.iloc[i]),
            "Missing_CpGs": report.quality.missing_cpg_count,
            "CPG_Coverage": report.quality.cpg_coverage,
            "Data_Quality": report.quality.grade,
            "Is_Demo": bundle.is_demo,
        })

    return pd.DataFrame(results)
