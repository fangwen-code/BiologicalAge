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


class GroundingError(AgentError):
    """LLM 报告与预测结果不一致，未通过 grounding 校验。"""
