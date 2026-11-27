"""
甲基化输入数据校验 —— 在进入模型前拦截脏数据。

设计原则：
- 只检查、不修改 DataFrame；修复由上层在用户确认后执行。
- 每个问题都是结构化的 ValidationIssue：code 稳定、message 可读、hint 可操作。
- DataQuality 汇总覆盖率、缺失率、需填充单元格数，供报告与置信度使用。
- 6 类规则：必需元数据、CpG 覆盖率、Beta 值域、缺失率、样本重复、性别/年龄值域。
"""

from collections.abc import Sequence
from enum import Enum
from typing import Any

import pandas as pd
from pydantic import BaseModel, Field


class Severity(str, Enum):
    """问题严重级别。"""

    ERROR = "error"      # 阻断预测
    WARNING = "warning"  # 可继续，但降低置信度
    INFO = "info"


class IssueCode:
    """稳定的问题代码，供前端/日志/测试程序化处理。"""

    EMPTY_DATAFRAME = "EMPTY_DATAFRAME"
    MISSING_REQUIRED_COLUMN = "MISSING_REQUIRED_COLUMN"
    EMPTY_SAMPLE_ID = "EMPTY_SAMPLE_ID"
    DUPLICATE_SAMPLE_ID = "DUPLICATE_SAMPLE_ID"
    LOW_CPG_COVERAGE = "LOW_CPG_COVERAGE"
    PARTIAL_CPG_COVERAGE = "PARTIAL_CPG_COVERAGE"
    NON_NUMERIC_CPG = "NON_NUMERIC_CPG"
    BETA_OUT_OF_RANGE = "BETA_OUT_OF_RANGE"
    BETA_MAYBE_PERCENTAGE = "BETA_MAYBE_PERCENTAGE"
    HIGH_MISSING_RATE = "HIGH_MISSING_RATE"
    INVALID_GENDER = "INVALID_GENDER"
    INVALID_CHRONOLOGICAL_AGE = "INVALID_CHRONOLOGICAL_AGE"


class ValidationIssue(BaseModel):
    """单条数据质量问题。"""

    code: str
    severity: Severity
    message: str
    field: str | None = None
    row: int | None = None          # 0-based 行号，便于前端定位
    sample_id: str | None = None
    value: Any | None = None
    hint: str | None = None
    fixable: bool = False
    details: dict[str, Any] = Field(default_factory=dict)


class DataQuality(BaseModel):
    """数据质量汇总，用于报告与置信度说明。"""

    sample_count: int
    cpg_required: int
    cpg_present: int
    cpg_coverage: float
    nan_ratio: float
    imputed_count: int
    duplicate_sample_count: int
    grade: str  # A / B / C / D
    block_prediction: bool
    missing_cpg_count: int = 0
    requires_confirmation: bool = False


class ConfirmationRequest(BaseModel):
    """需要用户确认的均值填充请求。

    只暴露数量和覆盖率，不暴露模型真实 CpG 位点名。
    """

    reason: str
    missing_cpg_count: int
    coverage: float
    imputed_count: int
    options: list[str] = Field(
        default_factory=lambda: ["fill_with_mean", "cancel"]
    )


class ValidationReport(BaseModel):
    """一次校验的完整结果。"""

    issues: list[ValidationIssue] = Field(default_factory=list)
    quality: DataQuality
    confirmation: ConfirmationRequest | None = None

    @property
    def errors(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity == Severity.ERROR]

    @property
    def warnings(self) -> list[ValidationIssue]:
        return [i for i in self.issues if i.severity == Severity.WARNING]

    @property
    def has_errors(self) -> bool:
        return bool(self.errors)

    def to_dict(self) -> dict[str, Any]:
        return self.model_dump(mode="json")


# ---------------------------------------------------------------------------
# 常量与工具
# ---------------------------------------------------------------------------

MAX_ROW_ISSUES = 10

_GENDER_VALUES = {"女", "男", "female", "male", "f", "m", "0", "1"}


def _issue(code: str, severity: Severity, message: str, **kwargs: Any) -> ValidationIssue:
    return ValidationIssue(code=code, severity=severity, message=message, **kwargs)


def _is_valid_gender(value: Any) -> bool:
    """接受 女/男、0/1、Female/Male、F/M，大小写与首尾空格不敏感。"""
    if pd.isna(value):
        return False

    # Gender 列有缺失值时 pandas 可能推断为 float，0.0/1.0 也要接受
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value).is_integer() and int(value) in (0, 1)

    return str(value).strip().lower() in _GENDER_VALUES


def _clean_id(value: Any) -> str | None:
    if pd.isna(value):
        return None
    text = str(value).strip()
    return text or None


def _sample_ids(df: pd.DataFrame) -> list[str | None]:
    if "SampleID" not in df.columns:
        return [None] * len(df)
    return [_clean_id(v) for v in df["SampleID"].tolist()]


def _to_numeric(cpg_df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """尽量向量化转数值，并统计无法转换的单元格数。"""
    try:
        return cpg_df.astype("float64"), 0
    except (TypeError, ValueError):
        numeric = cpg_df.apply(pd.to_numeric, errors="coerce")
        non_numeric = int((cpg_df.notna() & numeric.isna()).sum().sum())
        return numeric, non_numeric


def _grade(
    coverage: float,
    nan_ratio: float,
    has_errors: bool,
    warning_count: int,
) -> str:
    if has_errors:
        return "D"
    if coverage >= 0.999 and nan_ratio == 0 and warning_count == 0:
        return "A"
    if coverage >= 0.95 and nan_ratio <= 0.05:
        return "B"
    if coverage >= 0.8 and nan_ratio <= 0.2:
        return "C"
    return "D"


def _empty_report(required_count: int) -> ValidationReport:
    issue = _issue(
        IssueCode.EMPTY_DATAFRAME,
        Severity.ERROR,
        "输入数据为空，无法进行预测。",
        hint="请上传至少包含一个样本的甲基化数据文件。",
    )
    quality = DataQuality(
        sample_count=0,
        cpg_required=required_count,
        cpg_present=0,
        cpg_coverage=0.0,
        nan_ratio=0.0,
        imputed_count=0,
        duplicate_sample_count=0,
        grade="D",
        block_prediction=True,
        missing_cpg_count=required_count,
        requires_confirmation=False,
    )
    return ValidationReport(issues=[issue], quality=quality)


# ---------------------------------------------------------------------------
# 主入口
# ---------------------------------------------------------------------------

def validate_methylation_input(
    df: pd.DataFrame | None,
    train_cpg_names: Sequence[str],
    *,
    min_cpg_coverage: float = 0.5,
    auto_predict_coverage: float = 1.0,
    max_nan_ratio: float = 0.2,
    confirmation_nan_ratio: float = 0.0,
) -> ValidationReport:
    """校验甲基化输入，返回问题列表与质量汇总。

    只检查、不修改数据。是否阻断/是否需要人工确认由 DataQuality 决定：
    - coverage < min_cpg_coverage：硬阻断（预测不可信）；
    - min_cpg_coverage <= coverage < auto_predict_coverage：
      需要用户确认是否均值填充；默认 auto_predict_coverage=1.0，
      即任何位点未检出都先询问用户，不静默填充；
    - NaN 比例超过 confirmation_nan_ratio 时同样需要确认；默认 0，即任何空值都要确认。

    Args:
        df: 待校验的 DataFrame（SampleID / Gender / CpG 列）。
        train_cpg_names: 模型训练时使用的 CpG 位点名（仅内部使用，不对外输出）。
        min_cpg_coverage: 硬阻断下限，默认 50%。
        auto_predict_coverage: 自动预测下限，默认 100%（任何缺失都需确认）。
        max_nan_ratio: 单样本缺失率超过该值时给出警告。
        confirmation_nan_ratio: 空值比例超过该值时要求用户确认填充，默认 0。
    """
    required = list(dict.fromkeys(train_cpg_names))

    if df is None or len(df) == 0:
        return _empty_report(len(required))

    issues: list[ValidationIssue] = []
    sample_count = len(df)
    sample_ids = _sample_ids(df)

    # ---- 1. 必需元数据列 + 空 SampleID ----
    for column in ("SampleID", "Gender"):
        if column not in df.columns:
            issues.append(_issue(
                IssueCode.MISSING_REQUIRED_COLUMN,
                Severity.ERROR,
                f"缺少必需列：{column}",
                field=column,
                hint=(
                    "请检查表头；SampleID 与 Gender 为必需列"
                    "（Gender 是当前模型特征），Chronological_Age 可选。"
                ),
            ))

    if "SampleID" in df.columns:
        empty_positions = [i for i, sid in enumerate(sample_ids) if sid is None]
        for pos in empty_positions[:MAX_ROW_ISSUES]:
            issues.append(_issue(
                IssueCode.EMPTY_SAMPLE_ID,
                Severity.ERROR,
                f"第 {pos + 2} 行 SampleID 为空。",
                field="SampleID",
                row=pos,
                hint="请为每个样本填写唯一编号。",
            ))
        if len(empty_positions) > MAX_ROW_ISSUES:
            issues.append(_issue(
                IssueCode.EMPTY_SAMPLE_ID,
                Severity.ERROR,
                f"共 {len(empty_positions)} 行 SampleID 为空。",
                field="SampleID",
                details={"count": len(empty_positions)},
                hint="请为每个样本填写唯一编号。",
            ))

    # ---- 5. 样本重复 ----
    duplicate_sample_count = 0
    if "SampleID" in df.columns:
        duplicate_sample_count = int(df["SampleID"].duplicated().sum())
        dup_mask = df["SampleID"].duplicated(keep=False).tolist()
        dup_ids = sorted({
            sid
            for sid, is_dup in zip(sample_ids, dup_mask)
            if is_dup and sid is not None
        })
        if dup_ids:
            issues.append(_issue(
                IssueCode.DUPLICATE_SAMPLE_ID,
                Severity.ERROR,
                f"发现 {len(dup_ids)} 个重复的 SampleID。",
                field="SampleID",
                details={
                    "duplicate_sample_ids": dup_ids[:20],
                    "duplicate_count": duplicate_sample_count,
                },
                hint="请确保每个 SampleID 唯一，删除重复行后重试。",
            ))

    # ---- 6. 性别值域 ----
    if "Gender" in df.columns:
        invalid_positions = [
            i for i, value in enumerate(df["Gender"].tolist())
            if not _is_valid_gender(value)
        ]
        for pos in invalid_positions[:MAX_ROW_ISSUES]:
            issues.append(_issue(
                IssueCode.INVALID_GENDER,
                Severity.ERROR,
                f"第 {pos + 2} 行的 Gender 值无法识别。",
                field="Gender",
                row=pos,
                sample_id=sample_ids[pos] if pos < len(sample_ids) else None,
                value=df["Gender"].iloc[pos],
                hint="支持 女/男、0/1、Female/Male、F/M。",
            ))
        if len(invalid_positions) > MAX_ROW_ISSUES:
            issues.append(_issue(
                IssueCode.INVALID_GENDER,
                Severity.ERROR,
                f"共 {len(invalid_positions)} 行的 Gender 值无法识别。",
                field="Gender",
                details={"count": len(invalid_positions)},
                hint="支持 女/男、0/1、Female/Male、F/M。",
            ))

    # ---- 6. 年龄值域（可选列，不阻断预测） ----
    if "Chronological_Age" in df.columns:
        raw_age = df["Chronological_Age"]
        numeric_age = pd.to_numeric(raw_age, errors="coerce")
        invalid_age = raw_age.notna() & numeric_age.isna()
        out_of_range = numeric_age.notna() & (
            (numeric_age < 0) | (numeric_age > 120)
        )
        if invalid_age.any():
            issues.append(_issue(
                IssueCode.INVALID_CHRONOLOGICAL_AGE,
                Severity.WARNING,
                f"Chronological_Age 有 {int(invalid_age.sum())} 个非数值。",
                field="Chronological_Age",
                details={"count": int(invalid_age.sum())},
                hint="该列仅用于计算年龄差；无效值会被视为 N/A，不影响预测。",
            ))
        if out_of_range.any():
            issues.append(_issue(
                IssueCode.INVALID_CHRONOLOGICAL_AGE,
                Severity.WARNING,
                f"Chronological_Age 有 {int(out_of_range.sum())} 个值超出 0–120。",
                field="Chronological_Age",
                details={"count": int(out_of_range.sum())},
                hint="请检查年龄单位（岁/月）是否正确。",
            ))

    # ---- 2/3/4. CpG 覆盖率、Beta 值域、缺失率 ----
    coverage = 1.0
    nan_ratio = 0.0
    imputed_count = 0
    present: list[str] = []
    missing: list[str] = []

    if required:
        present = [c for c in required if c in df.columns]
        present_set = set(present)
        missing = [c for c in required if c not in present_set]
        coverage = len(present) / len(required)

        if coverage < min_cpg_coverage:
            issues.append(_issue(
                IssueCode.LOW_CPG_COVERAGE,
                Severity.ERROR,
                f"CpG 覆盖率仅 {coverage:.1%}，低于最低要求 "
                f"{min_cpg_coverage:.0%}，预测结果不可信。",
                details={
                    "coverage": round(coverage, 4),
                    "missing_count": len(missing),
                    "required": len(required),
                },
                hint="请确认数据使用的是 hg38 chr_pos 格式，并检查检测平台是否覆盖模型所需位点。",
            ))
        elif coverage < 1.0:
            issues.append(_issue(
                IssueCode.PARTIAL_CPG_COVERAGE,
                Severity.WARNING,
                f"未检出 {len(missing)} 个模型所需 CpG 位点"
                f"（覆盖率 {coverage:.1%}）。",
                details={
                    "coverage": round(coverage, 4),
                    "missing_count": len(missing),
                },
                hint="可选择使用训练集均值填充后继续；填充会降低预测置信度。",
            ))

        if present:
            cpg_df = df[present]
            numeric, non_numeric = _to_numeric(cpg_df)

            if non_numeric:
                issues.append(_issue(
                    IssueCode.NON_NUMERIC_CPG,
                    Severity.ERROR,
                    f"CpG 矩阵中有 {non_numeric} 个非数值单元格。",
                    details={"count": non_numeric},
                    hint="Beta 值应为 0–1 的数值；请检查文本、空格或单位。",
                ))

            min_val = numeric.min().min()
            max_val = numeric.max().max()
            if pd.notna(min_val) and pd.notna(max_val):
                out_of_range_count = int(
                    (numeric.lt(0) | numeric.gt(1)).sum().sum()
                )
                if min_val < 0 or max_val > 100:
                    issues.append(_issue(
                        IssueCode.BETA_OUT_OF_RANGE,
                        Severity.ERROR,
                        "Beta 值超出合理范围。",
                        details={
                            "min": float(min_val),
                            "max": float(max_val),
                            "out_of_range_count": out_of_range_count,
                        },
                        hint="Beta 值应在 0–1；请检查是否混入负值或其他量纲。",
                    ))
                elif max_val > 1:
                    issues.append(_issue(
                        IssueCode.BETA_MAYBE_PERCENTAGE,
                        Severity.WARNING,
                        "Beta 值疑似为 0–100 百分比，而不是 0–1。",
                        details={"min": float(min_val), "max": float(max_val)},
                        hint="若数据为百分比，请先除以 100；系统不会自动换算。",
                    ))

            nan_cells = int(cpg_df.isna().sum().sum())
            proportion_denominator = cpg_df.shape[1] * sample_count
            if proportion_denominator:
                nan_ratio = nan_cells / proportion_denominator
            imputed_count = nan_cells + len(missing) * sample_count

            nan_per_sample = cpg_df.isna().sum(axis=1) / max(cpg_df.shape[1], 1)
            over_threshold = nan_per_sample[nan_per_sample > max_nan_ratio]
            if len(over_threshold) > 0:
                worst_pos = int(nan_per_sample.to_numpy().argmax())
                issues.append(_issue(
                    IssueCode.HIGH_MISSING_RATE,
                    Severity.WARNING,
                    f"{len(over_threshold)} 个样本缺失率超过 "
                    f"{max_nan_ratio:.0%}，最高 {nan_per_sample.iloc[worst_pos]:.1%}。",
                    sample_id=(
                        sample_ids[worst_pos]
                        if worst_pos < len(sample_ids)
                        else None
                    ),
                    row=worst_pos,
                    value=round(float(nan_per_sample.iloc[worst_pos]), 4),
                    details={
                        "samples_over_threshold": int(len(over_threshold)),
                        "threshold": max_nan_ratio,
                    },
                    hint="缺失率过高会降低置信度；建议补齐数据，或确认接受均值填充。",
                ))
        else:
            imputed_count = len(required) * sample_count

    has_errors = any(i.severity == Severity.ERROR for i in issues)
    warning_count = sum(1 for i in issues if i.severity == Severity.WARNING)
    grade = _grade(coverage, nan_ratio, has_errors, warning_count)
    block_prediction = (
        has_errors
        or coverage < min_cpg_coverage
        # 疑似 0–100 百分比时不让预测，避免产生看似精确的错误结果；
        # 用户确认/换算后重新上传即可。
        or any(
            i.code == IssueCode.BETA_MAYBE_PERCENTAGE
            for i in issues
        )
    )

    # 只要存在未检出位点或空值：不硬拦截，交给用户确认是否均值填充。
    requires_confirmation = (
        not block_prediction
        and (
            coverage < auto_predict_coverage
            or nan_ratio > confirmation_nan_ratio
        )
    )
    confirmation = None
    if requires_confirmation:
        if missing:
            reason = (
                f"未检出 {len(missing)} 个模型所需 CpG 位点"
                f"（覆盖率 {coverage:.1%}，预计需填充 {imputed_count} 个单元格）；"
                "是否使用训练集均值填充后继续？"
            )
        else:
            reason = (
                f"检测到 {imputed_count} 个空值；"
                "是否使用训练集均值填充后继续？"
            )
        confirmation = ConfirmationRequest(
            reason=reason,
            missing_cpg_count=len(missing),
            coverage=round(coverage, 4),
            imputed_count=imputed_count,
        )

    quality = DataQuality(
        sample_count=sample_count,
        cpg_required=len(required),
        cpg_present=len(present),
        cpg_coverage=round(coverage, 4),
        nan_ratio=round(nan_ratio, 4),
        imputed_count=imputed_count,
        duplicate_sample_count=duplicate_sample_count,
        grade=grade,
        block_prediction=block_prediction,
        missing_cpg_count=len(missing),
        requires_confirmation=requires_confirmation,
    )
    return ValidationReport(
        issues=issues,
        quality=quality,
        confirmation=confirmation,
    )
