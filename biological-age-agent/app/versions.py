"""版本标识：让一次输出可以回溯到 prompt / 知识库 / 模型契约。

知识库版本用文件内容 SHA256 前 12 位，改一条知识就会变；
prompt 版本手工维护；模型契约版本对应 pkl 的 key 结构。

知识库路径按多个候选查找，避免部署时目录层级不同导致读到 "unknown"。
"""

import hashlib
import os
from functools import lru_cache
from pathlib import Path

APP_BUILD = "2026-12-01.single-sample-agent-mcp"
PROMPT_VERSION = "2026-11-30.report-v2"
MODEL_SCHEMA_VERSION = "pkl-v1"

_REPO_ROOT = Path(__file__).resolve().parent.parent


def kb_candidates() -> list[Path]:
    """知识库文件候选路径，按优先级排序。"""
    candidates: list[Path] = []

    # 最关键：以真正加载知识库的模块为准，避免目录层级不同导致猜错
    try:
        from agent import knowledge_tool

        candidates.append(
            Path(knowledge_tool.__file__).resolve().parent
            / "knowledge_base.json"
        )
    except Exception:
        pass

    env_path = os.getenv("KNOWLEDGE_BASE_PATH", "").strip()
    if env_path:
        candidates.append(Path(env_path))

    candidates.append(_REPO_ROOT / "agent" / "knowledge_base.json")
    candidates.append(Path.cwd() / "agent" / "knowledge_base.json")
    return candidates


def kb_path() -> Path | None:
    for candidate in kb_candidates():
        if candidate.exists():
            return candidate
    return None


@lru_cache(maxsize=1)
def kb_version() -> str:
    path = kb_path()
    if path is None:
        return "unknown"
    try:
        return hashlib.sha256(path.read_bytes()).hexdigest()[:12]
    except OSError:
        return "unknown"


def get_versions() -> dict:
    return {
        "build": APP_BUILD,
        "prompt": PROMPT_VERSION,
        "knowledge_base": kb_version(),
        "model_schema": MODEL_SCHEMA_VERSION,
    }
