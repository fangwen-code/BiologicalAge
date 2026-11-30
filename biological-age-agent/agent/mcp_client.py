"""
MCP client：连接外部 MCP server（stdio），把工具暴露给 Agent。

设计取舍：
- **每次调用建立一次会话**：低频证据检索，避免长连接在 FastAPI 事件循环里
  的生命周期问题；代价是约 100–300ms 启动开销；
- 只允许白名单 server（仓库内路径），不接受用户传入命令/URL；
- 调用超时、结果截断、失败返回结构化错误；
- 依赖未安装时 is_mcp_available() 为 False，上层自动隐藏该工具。
"""

import asyncio
import json
import logging
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional

logger = logging.getLogger(__name__)

PUBMED_SERVER = (
    Path(__file__).resolve().parent.parent / "mcp_servers" / "pubmed_server.py"
)
DEFAULT_TIMEOUT = 20.0


def _env_bool(name: str, default: bool) -> bool:
    raw = os.getenv(name)
    if raw is None or raw.strip() == "":
        return default
    return raw.strip().lower() not in ("0", "false", "no", "off")


def _server_importable() -> bool:
    """server 端可导入：fastmcp（推荐）或 mcp 1.x 内置 FastMCP。"""
    try:
        from fastmcp import FastMCP  # noqa: F401
        return True
    except Exception:
        pass
    try:
        from mcp.server.fastmcp import FastMCP  # noqa: F401
        return True
    except Exception:
        return False


def client_backend() -> Optional[str]:
    """返回可用客户端后端：fastmcp / mcp1 / None。"""
    try:
        from fastmcp import Client  # noqa: F401

        return "fastmcp"
    except Exception:
        pass
    try:
        from mcp import ClientSession  # noqa: F401
        from mcp.client.stdio import stdio_client  # noqa: F401

        return "mcp1"
    except Exception:
        return None


def is_mcp_available() -> bool:
    if not _env_bool("MCP_ENABLED", True):
        return False
    if not PUBMED_SERVER.exists():
        return False
    return client_backend() is not None and _server_importable()


def _server_params():
    from mcp import StdioServerParameters

    return StdioServerParameters(
        command=sys.executable,
        args=[str(PUBMED_SERVER)],
        env=dict(os.environ),
    )


def _extract_text(result: Any) -> str:
    """兼容 fastmcp 与官方 SDK 的返回形态。"""
    if result is None:
        return ""
    if isinstance(result, str):
        return result
    if isinstance(result, (list, tuple)):
        parts = []
        for item in result:
            text = getattr(item, "text", None)
            parts.append(text if text is not None else str(item))
        return "\n".join(parts)
    content = getattr(result, "content", None)
    if content is not None:
        return _extract_text(content)
    data = getattr(result, "data", None)
    if data is not None:
        try:
            return json.dumps(data, ensure_ascii=False, default=str)
        except Exception:
            return str(data)
    return str(result)


async def _guard(factory, timeout: float) -> Dict[str, Any]:
    try:
        return await asyncio.wait_for(factory(), timeout=timeout)
    except asyncio.TimeoutError:
        return {"ok": False, "error": "TIMEOUT"}
    except Exception as e:
        logger.warning("MCP call failed (%s)", type(e).__name__)
        return {"ok": False, "error": type(e).__name__}


async def _call_fastmcp(
    tool_name: str, arguments: Dict[str, Any], timeout: float
) -> Dict[str, Any]:
    from fastmcp import Client

    async def _inner():
        try:
            client_cm = Client(str(PUBMED_SERVER))
        except TypeError:
            from fastmcp.client.transports import PythonStdioTransport

            client_cm = Client(PythonStdioTransport(str(PUBMED_SERVER)))

        async with client_cm as client:
            listed = await client.list_tools()
            allowed = {
                getattr(tool, "name", str(tool)) for tool in listed or []
            }
            if tool_name not in allowed:
                return {
                    "ok": False,
                    "error": "TOOL_NOT_FOUND",
                    "available": sorted(str(name) for name in allowed),
                }
            try:
                result = await client.call_tool(tool_name, arguments)
            except TypeError:
                result = await client.call_tool(
                    tool_name, arguments=arguments
                )
            return {
                "ok": True,
                "content": _extract_text(result)[:4000],
                "is_error": bool(
                    getattr(result, "is_error", False)
                    or getattr(result, "isError", False)
                ),
            }

    return await _guard(_inner, timeout)


async def _call_mcp1(
    tool_name: str, arguments: Dict[str, Any], timeout: float
) -> Dict[str, Any]:
    from mcp import ClientSession
    from mcp.client.stdio import stdio_client

    async def _inner():
        async with stdio_client(_server_params()) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                listed = await session.list_tools()
                allowed = {
                    tool.name for tool in getattr(listed, "tools", []) or []
                }
                if tool_name not in allowed:
                    return {
                        "ok": False,
                        "error": "TOOL_NOT_FOUND",
                        "available": sorted(allowed),
                    }
                result = await session.call_tool(tool_name, arguments)
                return {
                    "ok": True,
                    "content": _extract_text(result)[:4000],
                    "is_error": bool(getattr(result, "isError", False)),
                }

    return await _guard(_inner, timeout)


async def _call(
    tool_name: str, arguments: Dict[str, Any], timeout: float
) -> Dict[str, Any]:
    backend = client_backend()
    if backend == "fastmcp":
        return await _call_fastmcp(tool_name, arguments, timeout)
    if backend == "mcp1":
        return await _call_mcp1(tool_name, arguments, timeout)
    return {"ok": False, "error": "MCP_UNAVAILABLE"}


async def search_pubmed(
    query: str,
    max_results: int = 3,
    timeout: float = DEFAULT_TIMEOUT,
) -> str:
    """调用 PubMed MCP server，返回 JSON 字符串。"""
    if not is_mcp_available():
        return json.dumps(
            {"error": "MCP_UNAVAILABLE", "message": "外部证据检索未启用。"},
            ensure_ascii=False,
        )

    outcome = await _call(
        "search_pubmed",
        {"query": query, "max_results": max_results},
        timeout=timeout,
    )
    if not outcome.get("ok"):
        return json.dumps(
            {"error": outcome.get("error", "MCP_FAILED")},
            ensure_ascii=False,
        )
    return outcome.get("content") or "{}"


async def list_tools(timeout: float = DEFAULT_TIMEOUT) -> List[str]:
    """调试用：列出外部 server 的工具名。"""
    if not is_mcp_available():
        return []

    backend = client_backend()
    if backend == "fastmcp":
        from fastmcp import Client

        async def _inner():
            async with Client(str(PUBMED_SERVER)) as client:
                listed = await client.list_tools()
                return [
                    getattr(tool, "name", str(tool)) for tool in listed or []
                ]

    else:
        from mcp import ClientSession
        from mcp.client.stdio import stdio_client

        async def _inner():
            async with stdio_client(_server_params()) as (read, write):
                async with ClientSession(read, write) as session:
                    await session.initialize()
                    listed = await session.list_tools()
                    return [
                        tool.name
                        for tool in getattr(listed, "tools", []) or []
                    ]

    try:
        return await asyncio.wait_for(_inner(), timeout=timeout)
    except Exception as e:
        logger.warning("MCP list_tools failed (%s)", type(e).__name__)
        return []


def diagnose() -> Dict[str, Any]:
    """逐项说明为什么可用/不可用，便于本地排查。"""
    import importlib.util

    checks: Dict[str, Any] = {
        "env_MCP_ENABLED": os.getenv("MCP_ENABLED", "(unset → default true)"),
        "server_path": str(PUBMED_SERVER),
        "server_exists": PUBMED_SERVER.exists(),
        "fastmcp_installed": importlib.util.find_spec("fastmcp") is not None,
        "mcp_installed": importlib.util.find_spec("mcp") is not None,
    }

    for module_name in ("fastmcp", "mcp"):
        try:
            module = __import__(module_name)
            checks[f"{module_name}_version"] = getattr(
                module, "__version__", "unknown"
            )
        except Exception as e:
            checks[f"{module_name}_error"] = f"{type(e).__name__}: {e}"

    checks["client_backend"] = client_backend() or "(none)"
    checks["server_importable"] = _server_importable()
    checks["available"] = is_mcp_available()

    if not checks["available"]:
        if not checks["server_exists"]:
            checks["hint"] = "mcp_servers/pubmed_server.py 不存在，请同步仓库文件。"
        elif checks["client_backend"] == "(none)":
            checks["hint"] = (
                "没有可用的 MCP 客户端。推荐 pip install fastmcp"
                '（或 pip install "mcp>=1.2,<2"）'
            )
        elif not checks["server_importable"]:
            checks["hint"] = (
                "server 端 FastMCP 不可导入：pip install fastmcp"
                '（mcp 2.x 已把 FastMCP 改名为 MCPServer）'
            )
        else:
            checks["hint"] = "MCP_ENABLED 被关闭。"
    return checks


if __name__ == "__main__":
    import json

    print(json.dumps(diagnose(), ensure_ascii=False, indent=2))
    if is_mcp_available():
        print("tools:", asyncio.run(list_tools()))
    else:
        print("修复建议见 hint 字段。")
