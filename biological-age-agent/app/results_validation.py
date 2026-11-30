"""
已预测结果文件的轻量校验。

结果文件来自经典版 /predict 或用户自行整理，必须至少包含：
Sample_ID / Predicted_Age / Risk_Level。

只做校验与规范化，不重新预测；手工改过的值以文件为准。
"""

from typing import Any, Dict, List

import numpy as np
import pandas as pd

from app.errors import ResultsFileError

_ID_CANDIDATES = ("Sample_ID", "SampleID", "sample_id", "样本编号")
_REQUIRED = ("Predicted_Age", "Risk_Level")

# 白名单：结果文件里的其他列（姓名、电话等）既不进上传暂存，也不进 LLM prompt
_ALLOWED_COLUMNS = {
    "Chronological_Age",
    "Predicted_Age",
    "Age_Gap",
    "Risk_Level",
    "Clinical_Suggestion",
    "Imputed_CpGs",
    "Missing_CpGs",
    "CPG_Coverage",
    "Data_Quality",
    "Is_Demo",
}


def _find_column(df: pd.DataFrame, candidates: tuple[str, ...]) -> str | None:
    for name in candidates:
        if name in df.columns:
            return name
    return None


def validate_results_dataframe(df: pd.DataFrame) -> List[Dict[str, Any]]:
    """校验并返回规范化后的结果行。

    Raises:
        ResultsFileError: 缺列、空文件、年龄非法、样本编号为空或重复。
    """
    if df is None or len(df) == 0:
        raise ResultsFileError(
            "结果文件为空。", code="RESULTS_EMPTY"
        )

    id_col = _find_column(df, _ID_CANDIDATES)
    missing = [c for c in _REQUIRED if c not in df.columns]
    if id_col is None or missing:
        raise ResultsFileError(
            "结果文件缺少必需列："
            + ", ".join(([id_col] if id_col else ["Sample_ID"]) + missing),
            code="RESULTS_MISSING_COLUMN",
        )

    ages = pd.to_numeric(df["Predicted_Age"], errors="coerce")
    invalid_age = int((df["Predicted_Age"].notna() & ages.isna()).sum())
    out_of_range = int((ages.notna() & ((ages < 0) | (ages > 120))).sum())
    if invalid_age or out_of_range:
        raise ResultsFileError(
            f"Predicted_Age 有 {invalid_age} 个非数值、"
            f"{out_of_range} 个超出 0–120。",
            code="RESULTS_INVALID_AGE",
        )

    sample_ids = df[id_col].astype("string").str.strip()
    empty = int((sample_ids.isna() | (sample_ids == "")).sum())
    if empty:
        raise ResultsFileError(
            f"有 {empty} 行 Sample_ID 为空。",
            code="RESULTS_INVALID_SAMPLE",
        )
    duplicated = int(sample_ids.duplicated().sum())
    if duplicated:
        raise ResultsFileError(
            f"发现 {duplicated} 个重复的 Sample_ID。",
            code="RESULTS_INVALID_SAMPLE",
        )

    rows: List[Dict[str, Any]] = []
    for _, raw in df.iterrows():
        row: Dict[str, Any] = {"Sample_ID": str(raw[id_col]).strip()}
        for key in _ALLOWED_COLUMNS:
            if key not in df.columns:
                continue
            value = raw[key]
            if pd.isna(value):
                row[key] = None
            elif key == "Is_Demo":
                # Excel 里可能是 "False" 字符串，不能用 bool() 直接判断
                row[key] = str(value).strip().lower() in (
                    "1", "true", "yes", "y", "是"
                )
            elif isinstance(value, np.generic):
                # 避免 numpy 标量进入 JSON 序列化
                row[key] = value.item()
            else:
                row[key] = value
        rows.append(row)
    return rows


def summarize_rows(rows: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """给选择列表用的精简字段。"""
    summary = []
    for row in rows:
        summary.append({
            "sample_id": row.get("Sample_ID"),
            "predicted_age": row.get("Predicted_Age"),
            "age_gap": row.get("Age_Gap"),
            "risk_level": row.get("Risk_Level"),
            "data_quality": row.get("Data_Quality"),
        })
    return summary
