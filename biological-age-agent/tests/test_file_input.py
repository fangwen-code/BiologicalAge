"""A1 文件读取加固 —— 失败测试先行。

覆盖：大小限制、编码探测、BOM、分隔符嗅探、.xls 分支、结构化异常。
"""

import asyncio

import pandas as pd
import pytest

from app.errors import EncodingError, FileParseError, FileTooLargeError
from app.utils import read_input_file, read_upload_limited


def test_rejects_oversize_file(monkeypatch):
    """超过大小上限应抛 FileTooLargeError，而不是读进内存再 OOM。"""
    monkeypatch.setattr("app.utils.MAX_FILE_SIZE", 1024)
    with pytest.raises(FileTooLargeError):
        read_input_file(b"0" * 1025, "big.csv")


def test_gbk_csv_decoded():
    """GBK/GB18030 编码的中文 CSV 应能正确解析。"""
    content = "SampleID,Gender\nS1,女\n".encode("gb18030")
    df = read_input_file(content, "test.csv")
    assert df["Gender"].iloc[0] == "女"


def test_utf8_bom_csv_strips_bom():
    """带 BOM 的 UTF-8 文件不应把 BOM 带进列名。"""
    content = "﻿SampleID,Gender\nS1,女\n".encode("utf-8")
    df = read_input_file(content, "test.csv")
    assert list(df.columns) == ["SampleID", "Gender"]


def test_txt_with_comma_delimiter_is_sniffed():
    """.txt 不应硬编码为 tab，逗号分隔也应能识别。"""
    content = "SampleID,Gender\nS1,女\n".encode("utf-8")
    df = read_input_file(content, "test.txt")
    assert list(df.columns) == ["SampleID", "Gender"]


def test_tsv_with_tab_delimiter():
    """.tsv 固定按 tab 解析。"""
    content = "SampleID\tGender\nS1\t女\n".encode("utf-8")
    df = read_input_file(content, "test.tsv")
    assert list(df.columns) == ["SampleID", "Gender"]


def test_csv_with_semicolon_delimiter_is_sniffed():
    """分号分隔的 CSV 在科研数据里很常见，应能识别。"""
    content = "SampleID;Gender\nS1;女\n".encode("utf-8")
    df = read_input_file(content, "test.csv")
    assert list(df.columns) == ["SampleID", "Gender"]


def test_xls_uses_xlrd_engine(monkeypatch):
    """.xls 必须走 xlrd，openpyxl 不支持 legacy .xls。"""
    calls = {}

    def fake_read_excel(*args, **kwargs):
        calls["engine"] = kwargs.get("engine")
        return pd.DataFrame({"SampleID": ["S1"]})

    monkeypatch.setattr("app.utils.pd.read_excel", fake_read_excel)
    df = read_input_file(b"fake-xls-bytes", "test.xls")
    assert calls["engine"] == "xlrd"
    assert df["SampleID"].iloc[0] == "S1"


def test_empty_file_raises_structured_error():
    """空文件应给出可操作的 FileParseError，而不是 pandas 的 EmptyDataError。"""
    with pytest.raises(FileParseError):
        read_input_file(b"", "test.csv")


def test_binary_disguised_as_csv_raises_encoding_error():
    """扩展名是 csv、内容却是二进制时，应抛 EncodingError。"""
    with pytest.raises(EncodingError):
        read_input_file(b"SampleID,Gender\nS1,\x00\x01\x02\n", "test.csv")


def test_malformed_xlsx_raises_parse_error():
    """损坏的 xlsx 应被包装为 FileParseError，而不是原始异常类型。"""
    with pytest.raises(FileParseError):
        read_input_file(b"not-an-excel-file", "test.xlsx")


@pytest.mark.parametrize(
    "exc", [FileTooLargeError, EncodingError, FileParseError]
)
def test_file_errors_are_value_errors(exc):
    """文件类异常继续继承 ValueError，保证 /predict 返回 400 家族。"""
    assert issubclass(exc, ValueError)


class _FakeUpload:
    """只实现 read(n) 的最小 UploadFile 替身。"""

    def __init__(self, data: bytes):
        self._data = data

    async def read(self, n: int = -1) -> bytes:
        return self._data if n < 0 else self._data[:n]


def test_read_upload_limited_rejects_oversize(monkeypatch):
    """读取 UploadFile 时只读 limit+1 字节，超限立即拒绝。"""
    monkeypatch.setattr("app.utils.MAX_FILE_SIZE", 8)
    with pytest.raises(FileTooLargeError):
        asyncio.run(read_upload_limited(_FakeUpload(b"0123456789")))


def test_read_upload_limited_accepts_within_limit(monkeypatch):
    """未超限时返回完整内容。"""
    monkeypatch.setattr("app.utils.MAX_FILE_SIZE", 8)
    content = asyncio.run(read_upload_limited(_FakeUpload(b"12345678")))
    assert content == b"12345678"
