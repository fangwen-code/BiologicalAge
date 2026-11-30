"""
类型化异常 —— 将数据校验与模型错误分类为可路由的异常类型。

用于替代在编排层通过字符串匹配异常消息来判断错误类型的做法，
保证错误分类在异常消息文本变化时依然稳定。
"""

from typing import Any


class AgentError(Exception):
    """Agent 层异常基类。"""


# ----------------------------------------------------------------------
# 数据校验类（继承 ValueError，/predict 返回 400）
# ----------------------------------------------------------------------

class CpgFormatError(ValueError):
    """未检测到有效的 CpG 位点列（hg38 chr_pos 格式）。"""


class CgPrefixError(ValueError):
    """检测到 cg 开头的探针，需要先转换。"""


class GenderError(ValueError):
    """性别列存在无法识别的值。"""


class DuplicateSampleError(ValueError):
    """存在重复的 SampleID。"""


class MissingCpgsError(ValueError):
    """fill_missing=False 时存在缺失的 CpG 位点。"""


class FileTooLargeError(ValueError):
    """上传文件超过大小上限。"""


class EncodingError(ValueError):
    """文本编码无法识别，或内容实际为二进制。"""


class FileParseError(ValueError):
    """文件扩展名不支持、文件为空或解析失败。"""


class InputValidationError(ValueError):
    """甲基化输入未通过校验，携带结构化 ValidationReport。"""

    def __init__(self, report: Any):
        self.report = report
        issues = getattr(report, "issues", [])
        summary = "; ".join(
            f"{getattr(issue, 'code', 'ISSUE')}: "
            f"{getattr(issue, 'message', '')}"
            for issue in issues[:3]
        )
        super().__init__(summary or "Input validation failed")


class ConfirmationRequiredError(ValueError):
    """需要用户确认是否均值填充后才能继续预测。"""

    def __init__(self, report: Any):
        self.report = report
        confirmation = getattr(report, "confirmation", None)
        reason = getattr(
            confirmation,
            "reason",
            "需要确认是否填充缺失的 CpG 位点。",
        )
        super().__init__(reason)


# ----------------------------------------------------------------------
# 模型类（继承 AgentError，/predict 返回 500）
# ----------------------------------------------------------------------

class ModelLoadError(AgentError):
    """模型文件缺失或加载失败。"""


class ModelCompatibilityError(AgentError):
    """模型与当前运行环境依赖不兼容。"""


class ResultsFileError(ValueError):
    """已预测结果文件校验失败（缺列/空/年龄非法/样本编号异常）。"""

    def __init__(self, message: str, code: str = "RESULTS_INVALID"):
        super().__init__(message)
        self.code = code


class UploadExpiredError(ValueError):
    """上传暂存不存在、已过期，或不属于当前会话。"""

    def __init__(self, message: str = "上传记录已过期，请重新上传文件。"):
        super().__init__(message)


class TooManySamplesError(ValueError):
    """单次上传样本数超过选择流程上限。"""

    def __init__(self, count: int, limit: int):
        super().__init__(
            f"样本数 {count} 超过单次选择上限 {limit}，请拆分文件后重试。"
        )
        self.count = count
        self.limit = limit


class SampleNotFoundError(ValueError):
    """用户指定的 sample_id 不在候选中。"""

    def __init__(self, sample_id: str):
        super().__init__(f"未找到样本 {sample_id}，请从列表中选择。")
        self.sample_id = sample_id


class GroundingError(AgentError):
    """LLM 报告与预测结果不一致，未通过 grounding 校验。

    reason 用于低基数指标：empty / parse / schema / mismatch。
    """

    def __init__(self, message: str, reason: str = "mismatch"):
        super().__init__(message)
        self.reason = reason
