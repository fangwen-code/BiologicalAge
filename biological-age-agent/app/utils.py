"""
工具函数模块。

文件读取加固：
- 大小上限，超限直接拒绝，避免全量读入内存；
- 编码探测（UTF-8 / UTF-8 BOM / GB18030），失败时给出可操作异常；
- 分隔符嗅探（逗号 / 分号 / tab / 竖线）；
- .xls 走 xlrd，.xlsx 走 openpyxl；
- 所有解析失败统一包装为 FileParseError / EncodingError / FileTooLargeError。
"""

import csv
import io
import re
from pathlib import Path
from typing import List

import numpy as np
import pandas as pd

from app.demo_constants import demo_cpg_names
from app.errors import EncodingError, FileParseError, FileTooLargeError

SUPPORTED_FORMATS = {".xlsx", ".xls", ".csv", ".tsv", ".txt"}

# 单文件大小上限：20 MB。超过后不再读入内存，直接拒绝。
MAX_FILE_SIZE = 20 * 1024 * 1024


def _looks_textual(text: str) -> bool:
    """判断解码结果是否像正常文本，过滤二进制误判。"""
    if not text:
        return False
    sample = text[:8192]
    bad = sum(
        1
        for ch in sample
        if (ord(ch) < 32 and ch not in "\n\r\t") or ch == "�"
    )
    return bad / len(sample) < 0.05


_LATIN_EXT_RE = re.compile(r"[Ā-ɏ]")
_CJK_RE = re.compile(r"[一-鿿]")


def _should_prefer_gb18030(utf8_text: str, gb_text: str) -> bool:
    """判断 GBK 的另一种解释是否更合理。

    典型场景：GBK 的「女」是 C5 AE，而 C5 AE 恰好也是合法 UTF-8 的「Ů」。
    此时 UTF-8 会解码成功但得到 Latin Extended 字符，而 GB18030 得到 CJK；
    对中文科研数据，优先保留 CJK 解释。
    """
    return (
        len(_LATIN_EXT_RE.findall(utf8_text)) > 0
        and len(_CJK_RE.findall(gb_text)) > len(_CJK_RE.findall(utf8_text))
    )


def _decode_text(content: bytes) -> str:
    """解码文本内容，处理 UTF-8 / GBK 的歧义字节。

    顺序：UTF-8 BOM → UTF-8 → GB18030；两者都成功时用 CJK 启发式裁决；
    最后用 charset-normalizer 兜底。

    Raises:
        EncodingError: 内容为二进制，或所有编码都无法识别。
    """
    if b"\x00" in content[:8192]:
        raise EncodingError(
            "检测到二进制内容，文件扩展名与实际格式可能不符；"
            "请另存为 UTF-8/GBK 文本后重试"
        )

    # BOM 是明确声明，直接信任
    if content.startswith(b"\xef\xbb\xbf"):
        try:
            text = content.decode("utf-8-sig")
        except UnicodeDecodeError as e:
            raise EncodingError("UTF-8 BOM 文件解码失败，请检查文件是否损坏") from e
        if _looks_textual(text):
            return text
        raise EncodingError("文件内容包含无法识别的字符，请另存为 UTF-8 后重试")

    utf8_text = None
    gb_text = None

    try:
        text = content.decode("utf-8")
        if _looks_textual(text):
            utf8_text = text
    except UnicodeDecodeError:
        pass

    try:
        text = content.decode("gb18030")
        if _looks_textual(text):
            gb_text = text
    except UnicodeDecodeError:
        pass

    if utf8_text is not None and gb_text is not None:
        return gb_text if _should_prefer_gb18030(utf8_text, gb_text) else utf8_text
    if utf8_text is not None:
        return utf8_text
    if gb_text is not None:
        return gb_text

    try:
        from charset_normalizer import from_bytes
    except ImportError:
        from_bytes = None

    if from_bytes is not None:
        best = from_bytes(content).best()
        if best is not None:
            text = str(best)
            if _looks_textual(text):
                return text

    raise EncodingError("无法识别文件编码，请另存为 UTF-8 或 GBK 后重试")


def _sniff_delimiter(text: str, default: str) -> str:
    """从前 5 行嗅探分隔符，失败时使用 default。"""
    sample = "\n".join(text.splitlines()[:5])
    if not sample:
        return default
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;|").delimiter
    except csv.Error:
        return default


def _read_text(content: bytes, ext: str) -> pd.DataFrame:
    """解析文本类文件（csv / tsv / txt）。"""
    text = _decode_text(content)

    if ext == ".tsv":
        sep = "\t"
    elif ext == ".csv":
        sep = _sniff_delimiter(text, default=",")
    else:
        sep = _sniff_delimiter(text, default="\t")

    try:
        return pd.read_csv(io.StringIO(text), sep=sep)
    except pd.errors.EmptyDataError as e:
        raise FileParseError("文件为空或没有可解析的列，请检查表头和内容") from e
    except Exception as e:
        raise FileParseError(f"文本解析失败：{e}") from e


def _read_excel(content: bytes, ext: str) -> pd.DataFrame:
    """解析 Excel 文件。.xls 必须走 xlrd，openpyxl 不支持 legacy .xls。"""
    engine = "xlrd" if ext == ".xls" else "openpyxl"
    try:
        return pd.read_excel(io.BytesIO(content), engine=engine)
    except ImportError as e:
        raise FileParseError(
            f"缺少 {engine} 解析依赖，请执行: pip install {engine}"
        ) from e
    except Exception as e:
        raise FileParseError(f"Excel 解析失败：{e}") from e


def read_input_file(content: bytes, filename: str) -> pd.DataFrame:
    """根据文件扩展名自动选择解析方式。

    Args:
        content: 上传文件的二进制内容。
        filename: 原始文件名（用于判断扩展名）。

    Returns:
        解析后的 DataFrame。

    Raises:
        FileTooLargeError: 文件超过 MAX_FILE_SIZE。
        EncodingError: 文本编码无法识别或内容为二进制。
        FileParseError: 扩展名不支持、文件为空或解析失败。
    """
    ext = Path(filename or "").suffix.lower()

    # 先判扩展名，保持旧行为：不支持的格式统一抛 "Unsupported ..."
    if ext not in SUPPORTED_FORMATS:
        raise FileParseError(
            f"Unsupported file format: {ext}. "
            f"Supported: {', '.join(sorted(SUPPORTED_FORMATS))}"
        )

    content = content or b""
    if len(content) > MAX_FILE_SIZE:
        raise FileTooLargeError(
            f"文件大小 {len(content) / 1024 / 1024:.1f} MB 超过上限 "
            f"{MAX_FILE_SIZE / 1024 / 1024:.0f} MB，请拆分后重试"
        )
    if not content:
        raise FileParseError("文件为空，请检查后重新上传")

    if ext in (".xlsx", ".xls"):
        return _read_excel(content, ext)
    return _read_text(content, ext)


async def read_upload_limited(
    file,
    max_bytes: int | None = None,
) -> bytes:
    """从 UploadFile 读取内容，超过上限立即拒绝。

    只读取 max_bytes + 1 字节，避免 `await file.read()` 把超大文件
    一次性读进内存导致 OOM。
    """
    limit = MAX_FILE_SIZE if max_bytes is None else max_bytes
    content = await file.read(limit + 1)
    if len(content) > limit:
        raise FileTooLargeError(
            f"文件超过 {limit / 1024 / 1024:.0f} MB 上限，请拆分后重试"
        )
    return content


def generate_demo(
    train_cpg_names: List[str] | None = None,
    n_samples: int = 3,
    n_cpgs: int = 5,
) -> io.BytesIO:
    """生成演示数据文件（合成占位 CpG + 合成演示模型可预测）。

    隐私约束：默认不读取、不输出模型真实 CpG 位点名，使用占位列
    （如 chr1_900000000）；上传后 Demo_Mode=1 会切换到合成演示模型。
    单元测试可传入 train_cpg_names 生成指定列。

    Args:
        train_cpg_names: 可选，传入时使用其中的位点名（仅供测试）。
        n_samples: 生成的样本数量。
        n_cpgs: 占位 CpG 列数，默认 5。

    Returns:
        包含示例数据的 Excel 文件的 BytesIO 对象。
    """
    np.random.seed(42)
    if train_cpg_names:
        n_demo = min(n_cpgs, len(train_cpg_names))
        demo_cpgs = np.random.choice(
            train_cpg_names, size=n_demo, replace=False
        ).tolist()
    else:
        # 占位列：格式合法，但不是模型真实位点。
        demo_cpgs = demo_cpg_names(n_cpgs)

    demo_data = {
        "SampleID": [f"Demo_Sample_{i+1:02d}" for i in range(n_samples)],
        **{
            cpg: [
                round(np.random.uniform(0.1, 0.9), 3)
                for _ in range(n_samples)
            ]
            for cpg in demo_cpgs
        },
        "Gender": ["女", 1, "男"][:n_samples] + ["女"] * max(0, n_samples - 3),
        "Chronological_Age": [52.5, 48.7, 65.2][:n_samples] + [40.0] * max(0, n_samples - 3),
        "Demo_Mode": [1] * n_samples,
    }

    column_names = [
        "SampleID",
        *demo_cpgs,
        "Gender",
        "Chronological_Age",
        "Demo_Mode",
    ]
    demo_df = pd.DataFrame(demo_data)[column_names]

    note = (
        "DEMO MODE: synthetic CpG placeholders + synthetic demo model; "
        "results are for pipeline demonstration only, not biological "
        "interpretation. Real prediction uses your own detected beta matrix. "
        "format: hg38 chr_pos, such as chr1_1234; "
        "CpGs starting with cg need conversion to hg38 chr_pos; "
        "beta value: 0-1; "
        "Gender: 女/男, 0/1, Female/Male, F/M"
    )
    demo_df["Note"] = [note] * n_samples

    output = io.BytesIO()
    demo_df.to_excel(output, index=False, engine="openpyxl")
    output.seek(0)
    return output
