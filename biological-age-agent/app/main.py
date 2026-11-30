"""
FastAPI 应用入口 —— 生物学年龄预测 API + Agent Chat。
"""

import asyncio
import hashlib
import io
import logging
import os
import re
import time
import uuid
from pathlib import Path
from typing import Any, Dict, Optional

from fastapi import FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import (
    HTMLResponse,
    JSONResponse,
    Response,
    StreamingResponse,
)
from jinja2 import Environment, FileSystemLoader

from app.errors import (
    CgPrefixError,
    ConfirmationRequiredError,
    CpgFormatError,
    DuplicateSampleError,
    EncodingError,
    FileParseError,
    FileTooLargeError,
    GenderError,
    InputValidationError,
    MissingCpgsError,
    ModelCompatibilityError,
    ModelLoadError,
    ResultsFileError,
    SampleNotFoundError,
    TooManySamplesError,
    UploadExpiredError,
)
from app.results_validation import summarize_rows, validate_results_dataframe
from app.uploads import get_upload_store
from app.model import load_model, predict_bio_age
from app.questionnaire import Questionnaire, QuestionnaireStore, build_personal_query
from app.utils import generate_demo, read_input_file, read_upload_limited
from agent.knowledge_tool import search_knowledge
from app.metrics import get_metrics
from agent.memory import ConversationMemory
from agent.orchestrator import AgentOrchestrator, _classify_prediction_error

logger = logging.getLogger("bio_age")

# --------------------------------------------------------------------------
# FastAPI 应用
# --------------------------------------------------------------------------

app = FastAPI(
    title="Biological Age Predictor",
    description="基于甲基化数据的生物学年龄预测 API",
    version="2.0.0",
)

_allowed_origins = [
    origin.strip()
    for origin in os.getenv(
        "ALLOWED_ORIGINS",
        "http://localhost:8000,http://127.0.0.1:8000",
    ).split(",")
    if origin.strip()
]

app.add_middleware(
    CORSMiddleware,
    allow_origins=_allowed_origins,
    allow_credentials=False,
    allow_methods=["GET", "POST"],
    allow_headers=["Content-Type", "X-Request-ID"],
)

TEMPLATES_DIR = Path(__file__).resolve().parent / "templates"
# auto_reload=True：改模板不必重启；代价是每次渲染检查 mtime
jinja_env = Environment(
    loader=FileSystemLoader(str(TEMPLATES_DIR)),
    auto_reload=True,
)


def render_template(name: str, context: dict = None) -> str:
    """渲染 Jinja2 模板并返回 HTML 字符串。"""
    template = jinja_env.get_template(name)
    return template.render(context or {})


# --------------------------------------------------------------------------
# 统一错误 envelope
# --------------------------------------------------------------------------

def _new_request_id() -> str:
    return uuid.uuid4().hex[:12]


MAX_SELECTION_SAMPLES = 20
_RISK_ORDER = {"higher risk": 0, "medium risk": 1, "lower risk": 2, "N/A": 3}


def _numeric(value: Any) -> float:
    return float(value) if isinstance(value, (int, float)) else 0.0


def _ordered_rows(rows: list[dict]) -> list[dict]:
    """选择列表顺序：风险优先，其次年龄差降序。"""
    return sorted(
        rows,
        key=lambda r: (
            _RISK_ORDER.get(str(r.get("Risk_Level") or "N/A"), 3),
            -_numeric(r.get("Age_Gap")),
        ),
    )


_RESELECT_PHRASES = ("换个样本", "换一个样本", "重新选择", "选择其他样本",
                     "换样本", "其他样本")


def _resolve_selection(
    message: str, rows: list[dict]
) -> Optional[dict]:
    """把用户自由文本解析成样本；无法确定时返回 None。

    顺序：精确 ID → 分词匹配 → 序号 → 风险描述。
    宁可返回 None（走普通问答），也不猜。
    """
    text = (message or "").strip()
    if not text:
        return None
    ordered = _ordered_rows(rows)

    for row in rows:
        if str(row.get("Sample_ID", "")).strip() == text:
            return row

    tokens = {
        token.lower()
        for token in re.findall(r"[\w\-一-鿿]+", text)
    }
    if text.lower() in tokens or tokens:
        matches = [
            row for row in rows
            if str(row.get("Sample_ID", "")).strip().lower() in tokens
        ]
        if len(matches) == 1:
            return matches[0]

    ordinal = re.search(r"第\s*(\d+)\s*(?:个|行|条)?", text)
    if ordinal:
        index = int(ordinal.group(1)) - 1
        if 0 <= index < len(ordered):
            return ordered[index]
    if re.fullmatch(r"\d+", text):
        index = int(text) - 1
        if 0 <= index < len(ordered):
            return ordered[index]

    if any(keyword in text for keyword in ("风险最高", "最高风险", "最严重")):
        return ordered[0] if ordered else None
    if any(keyword in text for keyword in ("风险最低", "最低风险")):
        return ordered[-1] if ordered else None
    return None


def _pick_row(rows: list[dict], sample_id: Optional[str]) -> dict:
    if not sample_id:
        if len(rows) == 1:
            return rows[0]
        raise SampleNotFoundError("")
    target = str(sample_id).strip()
    for row in rows:
        if str(row.get("Sample_ID", "")).strip() == target:
            return row
    raise SampleNotFoundError(target)


def _selection_response(
    rows: list[dict],
    upload_id: str,
    input_kind: str,
    session_id: str,
    request_id: str,
) -> dict:
    """多样本时返回选择列表；这一步不调用 LLM。"""
    ordered = _ordered_rows(rows)
    shown = ordered[:MAX_SELECTION_SAMPLES]
    samples = summarize_rows(shown)

    lines = [
        "🧬 **检测到多个样本**",
        "",
        f"共 {len(rows)} 个样本，请选择要解读的一个：",
        "",
    ]
    for item in samples:
        parts = [f"`{item['sample_id']}`"]
        age = item["predicted_age"]
        if isinstance(age, (int, float)):
            parts.append(f"预测 {age:.1f} 岁")
        if item["risk_level"]:
            parts.append(f"风险 {item['risk_level']}")
        if item["data_quality"]:
            parts.append(f"质量 {item['data_quality']}")
        lines.append("- " + "，".join(parts))

    if len(rows) > len(samples):
        lines.append(
            f"- …其余 {len(rows) - len(samples)} 个样本，"
            "请直接发送 sample_id 指定"
        )
    lines += ["", "选择后只解读这一个样本。"]

    return {
        "type": "sample_selection_required",
        "reply": "\n".join(lines),
        "session_id": session_id,
        "upload_id": upload_id,
        "input_kind": input_kind,
        "sample_count": len(rows),
        "samples": samples,
        "request_id": request_id,
    }


def _error_code_for(exc: Exception) -> tuple[int, str]:
    """把类型化异常映射为稳定的 HTTP 状态码 + 业务 code。"""
    if isinstance(exc, ConfirmationRequiredError):
        return 409, "CONFIRMATION_REQUIRED"
    if isinstance(exc, ResultsFileError):
        return 400, exc.code
    if isinstance(exc, UploadExpiredError):
        return 410, "UPLOAD_EXPIRED"
    if isinstance(exc, SampleNotFoundError):
        return 400, "SAMPLE_NOT_FOUND"
    if isinstance(exc, TooManySamplesError):
        return 413, "TOO_MANY_SAMPLES"
    if isinstance(exc, FileTooLargeError):
        return 413, "FILE_TOO_LARGE"
    if isinstance(exc, InputValidationError):
        return 400, "INPUT_VALIDATION_FAILED"
    if isinstance(exc, EncodingError):
        return 400, "ENCODING_ERROR"
    if isinstance(exc, FileParseError):
        return 400, "FILE_PARSE_ERROR"
    if isinstance(exc, CpgFormatError):
        return 400, "CPG_FORMAT_ERROR"
    if isinstance(exc, CgPrefixError):
        return 400, "CG_PREFIX_ERROR"
    if isinstance(exc, GenderError):
        return 400, "GENDER_ERROR"
    if isinstance(exc, DuplicateSampleError):
        return 400, "DUPLICATE_SAMPLE"
    if isinstance(exc, MissingCpgsError):
        return 400, "MISSING_CPGS"
    if isinstance(exc, ModelLoadError):
        return 503, "MODEL_UNAVAILABLE"
    if isinstance(exc, ModelCompatibilityError):
        return 503, "MODEL_UNAVAILABLE"
    if isinstance(exc, ValueError):
        return 400, "INVALID_INPUT"
    return 500, "INTERNAL_ERROR"


def _error_details(exc: Exception) -> Optional[dict]:
    """只返回结构化、可展示的 details；不含模型真实位点名。"""
    if isinstance(exc, ConfirmationRequiredError):
        report = getattr(exc, "report", None)
        confirmation = getattr(report, "confirmation", None)
        return confirmation.model_dump() if confirmation is not None else None
    if isinstance(exc, InputValidationError):
        report = getattr(exc, "report", None)
        if report is not None and hasattr(report, "to_dict"):
            return report.to_dict()
    return None


def _debug_errors() -> bool:
    return os.getenv("DEBUG_ERRORS", "").strip().lower() in (
        "1", "true", "yes", "on"
    )


def _error_message(exc: Exception) -> str:
    if isinstance(exc, FileTooLargeError):
        return str(exc)
    if isinstance(exc, (
        ConfirmationRequiredError,
        InputValidationError,
        EncodingError,
        FileParseError,
        CpgFormatError,
        CgPrefixError,
        GenderError,
        DuplicateSampleError,
        MissingCpgsError,
        ModelLoadError,
        ModelCompatibilityError,
        ResultsFileError,
        UploadExpiredError,
        SampleNotFoundError,
        TooManySamplesError,
    )):
        return str(exc)
    if isinstance(exc, ValueError):
        return "输入数据不合法，请检查文件格式后重试。"
    if _debug_errors():
        return f"服务内部错误（{type(exc).__name__}: {exc}）"
    return "服务内部错误，请稍后重试。"


def _error_response(request_id: str, exc: Exception) -> JSONResponse:
    status_code, code = _error_code_for(exc)
    return JSONResponse(
        status_code=status_code,
        content={
            "error": {
                "code": code,
                "message": _error_message(exc),
                "details": _error_details(exc),
                "request_id": request_id,
            }
        },
        headers={"X-Request-ID": request_id},
    )


# --------------------------------------------------------------------------
# 全局状态
# --------------------------------------------------------------------------

orchestrator = AgentOrchestrator()
sessions: Dict[str, ConversationMemory] = {}
questionnaire_store = QuestionnaireStore()


def _get_session(session_id: Optional[str] = None) -> ConversationMemory:
    """获取或创建 session 记忆。"""
    if session_id and session_id in sessions:
        return sessions[session_id]
    new_id = uuid.uuid4().hex
    sessions[new_id] = ConversationMemory()
    return sessions[new_id]


# --------------------------------------------------------------------------
# 事件
# --------------------------------------------------------------------------

@app.on_event("startup")
async def startup():
    try:
        load_model()
    except Exception as e:
        # 模型权重不随仓库分发：缺失时仍允许服务启动，Demo 可独立运行。
        logger.warning(
            "Real model unavailable (%s); demo mode remains available.",
            type(e).__name__,
        )


# --------------------------------------------------------------------------
# 路由：首页
# --------------------------------------------------------------------------

@app.get("/", response_class=HTMLResponse)
async def home():
    return render_template("index.html")


@app.get("/healthz")
async def healthz():
    """部署自检：当前代码版本、模型状态、Agent/MCP 能力、工具清单。"""
    import app.model as model_module

    from agent.langchain_agent import is_agent_available
    from agent.mcp_client import client_backend, is_mcp_available
    from app.versions import get_versions, kb_path

    registry_tools = sorted(orchestrator.tools.names())
    try:
        ui_hash = hashlib.sha256(
            (TEMPLATES_DIR / "index.html").read_bytes()
        ).hexdigest()[:8]
    except OSError:
        ui_hash = None

    resolved_kb = kb_path()
    return {
        "status": "ok",
        "versions": get_versions(),
        "ui_hash": ui_hash,
        "knowledge_base_path": str(resolved_kb) if resolved_kb else None,
        "model_loaded": model_module.scaler is not None,
        "features": {
            "single_sample_chat": True,
            "sample_selection": True,
            "agent_tools": is_agent_available(),
            "mcp": is_mcp_available(),
            "mcp_backend": client_backend() or None,
        },
        "registry_tools": registry_tools,
    }


@app.get("/favicon.ico", include_in_schema=False)
async def favicon():
    """浏览器自动请求；返回 204，避免日志里出现 404。"""
    return Response(status_code=204)


# --------------------------------------------------------------------------
# 路由：下载示例
# --------------------------------------------------------------------------

@app.get("/download-demo")
async def download_demo():
    # 演示数据：合成占位 CpG + 合成演示模型，不暴露真实模型位点。
    demo_file = generate_demo()
    return StreamingResponse(
        demo_file,
        media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        headers={"Content-Disposition": "attachment; filename=bio_age_demo_input_file.xlsx"},
    )


# --------------------------------------------------------------------------
# 路由：经典版预测
# --------------------------------------------------------------------------

@app.post("/predict")
async def predict(
    file: UploadFile = File(..., description="甲基化数据文件"),
    fill_missing: Optional[bool] = Query(
        default=None,
        description="None=部分缺失时要求确认；true=确认均值填充；false=严格模式",
    ),
):
    request_id = _new_request_id()
    t0 = time.time()
    try:
        content = await read_upload_limited(file)
        df = read_input_file(content, file.filename)
        # 预测是 CPU 密集调用，放线程池执行，避免阻塞事件循环
        result_df = await asyncio.to_thread(
            predict_bio_age, df, fill_missing=fill_missing
        )
        output = io.BytesIO()
        result_df.to_excel(output, index=False, engine="openpyxl")
        output.seek(0)
        duration_ms = (time.time() - t0) * 1000
        get_metrics().record_http_request("predict", "200", duration_ms)
        return StreamingResponse(
            output,
            media_type="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            headers={
                "Content-Disposition": "attachment; filename=bio_age_prediction_result.xlsx",
                "X-Request-ID": request_id,
            },
        )
    except Exception as e:
        status_code, code = _error_code_for(e)
        if status_code >= 500:
            # 服务端保留完整堆栈便于排查；响应体默认不暴露细节
            logger.exception(
                "predict failed request_id=%s error_type=%s",
                request_id,
                type(e).__name__,
            )
        get_metrics().record_http_request(
            "predict", str(status_code), (time.time() - t0) * 1000
        )
        get_metrics().record_error("predict", code)
        return _error_response(request_id, e)


# --------------------------------------------------------------------------
# 路由：生活方式问卷（个性化建议）
# --------------------------------------------------------------------------

@app.post("/questionnaire")
async def upload_questionnaire(q: Questionnaire):
    """上传生活方式问卷，按 sample_id 关联样本。

    Agent 生成报告时，会把命中问卷的知识条目并入建议——
    同一个年龄加速值的人，吸烟/压力/睡眠等情况不同，建议也随之不同。
    返回本次命中哪些知识条目，方便前端即时反馈。
    """
    questionnaire_store.save(q)
    query = build_personal_query(q)
    matched = search_knowledge(query, max_results=5) if query else []
    return {
        "sample_id": q.sample_id,
        "received": True,
        "personal_query": query,
        "matched_entries": [e.id for e in matched],
    }


# --------------------------------------------------------------------------
# 路由：Agent Chat
# --------------------------------------------------------------------------

@app.post("/chat")
async def chat(
    message: str = Form(...),
    file: Optional[UploadFile] = File(None),
    session_id: Optional[str] = Form(None),
    fill_missing: Optional[bool] = Form(None),
    sample_id: Optional[str] = Form(None),
    upload_id: Optional[str] = Form(None),
):
    """Agent 对话：解读契约是**单样本**。

    - 单样本文件 → 直接解读；
    - 多样本文件 → 返回 sample_selection_required（0 次 LLM）；
    - 已预测结果文件 → 校验后同样走选择流程。
    """
    request_id = _new_request_id()
    t0 = time.time()
    try:
        memory = _get_session(session_id)
        current_sid = next(k for k, v in sessions.items() if v is memory)

        rows: list[dict] = []
        input_kind = ""
        current_upload_id = upload_id or ""
        uploaded_now = False

        if upload_id:
            entry = get_upload_store().get(upload_id, current_sid)
            if entry is None:
                raise UploadExpiredError()
            rows = list(entry.rows)
            input_kind = entry.source
        elif file and file.filename:
            uploaded_now = True
            content = await read_upload_limited(file)
            if not content:
                raise FileParseError("文件为空，请检查后重新上传")
            df = read_input_file(content, file.filename)
            if "Predicted_Age" in df.columns:
                # 已预测结果文件：校验后直接作为候选
                rows = validate_results_dataframe(df)
                input_kind = "result"
            else:
                try:
                    result_df = await asyncio.to_thread(
                        predict_bio_age, df, fill_missing
                    )
                except ConfirmationRequiredError as e:
                    report = getattr(e, "report", None)
                    confirmation = getattr(report, "confirmation", None)
                    if confirmation is not None:
                        memory.set_pending_confirmation(
                            confirmation.model_dump()
                        )
                    reply = _classify_prediction_error(e)
                    get_metrics().record_error(
                        "chat", "CONFIRMATION_REQUIRED"
                    )
                    get_metrics().record_http_request(
                        "chat", "200", (time.time() - t0) * 1000
                    )
                    return {
                        "reply": reply,
                        "session_id": current_sid,
                        "type": "confirmation_required",
                        "confirmation": (
                            confirmation.model_dump()
                            if confirmation is not None
                            else None
                        ),
                        "trace": {
                            "type": "confirmation_required",
                            "mode": "prediction_interpretation",
                        },
                        "request_id": request_id,
                    }
                rows = result_df.to_dict(orient="records")
                input_kind = "prediction"

            if len(rows) > 1:
                current_upload_id = get_upload_store().put(
                    current_sid, input_kind, rows
                )
                memory.facts.pending_upload_id = current_upload_id
            else:
                memory.facts.pending_upload_id = ""

        # 没有显式 upload_id 时，回退到本会话最近一次待选择的上传
        if not rows and not uploaded_now and memory.facts.pending_upload_id:
            entry = get_upload_store().get(
                memory.facts.pending_upload_id, current_sid
            )
            if entry is not None:
                rows = list(entry.rows)
                input_kind = entry.source
                current_upload_id = entry.upload_id
            else:
                memory.facts.pending_upload_id = ""

        if not rows:
            result = await orchestrator.run(user_input=message, memory=memory)
        else:
            target = None
            if sample_id:
                target = _pick_row(rows, sample_id)
            elif len(rows) == 1:
                target = rows[0]
            else:
                wants_list = any(
                    phrase in message for phrase in _RESELECT_PHRASES
                )
                if not wants_list:
                    target = _resolve_selection(message, rows)
                if target is None and (uploaded_now or wants_list):
                    get_metrics().record_http_request(
                        "chat", "200", (time.time() - t0) * 1000
                    )
                    return _selection_response(
                        rows=rows,
                        upload_id=current_upload_id,
                        input_kind=input_kind,
                        session_id=current_sid,
                        request_id=request_id,
                    )

            if target is None and not memory.facts.sample_id:
                # 尚未选择过样本：始终返回选择列表，避免误答“请上传文件”
                get_metrics().record_http_request(
                    "chat", "200", (time.time() - t0) * 1000
                )
                return _selection_response(
                    rows=rows,
                    upload_id=current_upload_id,
                    input_kind=input_kind,
                    session_id=current_sid,
                    request_id=request_id,
                )

            if target is None:
                # 已绑定样本后，无关问题走普通问答/Agent
                result = await orchestrator.run(
                    user_input=message, memory=memory
                )
            else:
                memory.bind_sample(str(target.get("Sample_ID", "")))
                result = await orchestrator.run(
                    user_input=message,
                    existing_results=[target],
                    memory=memory,
                    questionnaire_store=questionnaire_store,
                    mode_hint=(
                        "prediction_interpretation"
                        if input_kind == "prediction"
                        else "result_interpretation"
                    ),
                )

        reply = _format_agent_reply(result, bool(rows))
        memory.add_turn(message, reply, analysis_type=result.get("mode"))

        # 预测失败/待确认不会抛异常，但应作为业务错误暴露出来
        result_type = result.get("type")
        if result_type == "prediction_error":
            get_metrics().record_error("chat", "PREDICTION_ERROR")
        elif result_type == "confirmation_required":
            get_metrics().record_error("chat", "CONFIRMATION_REQUIRED")

        duration_ms = (time.time() - t0) * 1000
        get_metrics().record_http_request("chat", "200", duration_ms)

        return {
            "reply": reply,
            "session_id": current_sid,
            "sample_id": memory.facts.sample_id or None,
            "upload_id": current_upload_id or None,
            "trace": result,
            "duration_ms": round(duration_ms, 1),
            "request_id": request_id,
        }

    except Exception as e:
        if _error_code_for(e)[0] >= 500:
            logger.exception(
                "chat failed request_id=%s error_type=%s",
                request_id,
                type(e).__name__,
            )
        status_code, code = _error_code_for(e)
        get_metrics().record_http_request(
            "chat", str(status_code), (time.time() - t0) * 1000
        )
        get_metrics().record_error("chat", code)
        message = _error_message(e)
        # 业务错误用真实状态码；前端同时兼容 200 + error 的旧格式
        return JSONResponse(
            status_code=status_code,
            content={
                "reply": message,
                "session_id": session_id or "",
                "trace": {},
                "request_id": request_id,
                "error": {
                    "code": code,
                    "message": message,
                    "details": _error_details(e),
                    "request_id": request_id,
                },
            },
            headers={"X-Request-ID": request_id},
        )


def _format_agent_reply(result: dict, has_file: bool) -> str:
    """将 Agent 结果格式化为可读文本。

    优先级：LLM 报告 > 结构化模板。
    """
    mode = result.get("mode", "knowledge")
    demo_prefix = _demo_prefix(result)

    # ★ 追问优先（必须在 guidance 之前检查）
    if result.get("type") == "follow_up":
        llm_answer = result.get("llm_answer")
        if llm_answer:
            return llm_answer
        return result.get("message", "请具体描述你想了解的内容。")

    # ★ 需要用户确认均值填充
    if result.get("type") == "confirmation_required":
        return result.get("message", "请确认是否使用均值填充后继续。")

    # ★ 预测错误 → 友好修正指引
    if result.get("type") == "prediction_error":
        return result.get("message", "⚠️ 分析异常，请检查数据格式后重试。")

    # 无数据 → 引导
    if mode in ("guidance", "knowledge"):
        return (
            "🧬 **生物学年龄分析助手**\n\n"
            "请上传你的甲基化数据文件（支持 xlsx/csv/tsv/txt），"
            "我会为你预测生物学年龄并生成分析报告。"
        )

    quality_line = _quality_line(result)

    # LLM 报告优先
    llm_report = result.get("llm_report")
    if llm_report and result.get("report_source") == "llm":
        ktext = result.get("knowledge_text", "")
        parts = [llm_report]
        if quality_line:
            parts.append(quality_line)
        if ktext:
            parts.append(ktext)
        return demo_prefix + "\n\n".join(parts)

    # 模板兜底
    tool_data = result.get("tool_results", {})
    meth_data = tool_data.get("methylation_clock")
    if not meth_data:
        return "分析完成，但未获取到甲基化预测结果。"

    if isinstance(meth_data, dict):
        rows = [meth_data]
    elif isinstance(meth_data, list):
        rows = meth_data
    else:
        return f"分析完成，但结果格式异常: {type(meth_data)}"

    if len(rows) == 0:
        return "分析完成，但结果为空。"

    import datetime
    today = datetime.date.today().strftime("%Y-%m-%d")
    lines = [f"📊 **分析结果（{today}）**\n"]
    if quality_line:
        lines.append(f"> {quality_line}\n")

    for i, row in enumerate(rows):
        sid = (
            row.get("Sample_ID")
            or row.get("SampleID")
            or row.get("sample_id")
            or f"样本{i + 1}"
        )
        age = row.get("Predicted_Age", "N/A")
        risk = row.get("Risk_Level", "N/A")
        ca = row.get("Chronological_Age")
        gap = row.get("Age_Gap")
        suggestion = row.get("Clinical_Suggestion", "")

        lines.append(f"**{sid}**")
        lines.append(f"- 生物学年龄：**{age} 岁**")
        if ca and ca != "N/A" and gap and gap != "N/A":
            lines.append(f"- 实际年龄：{ca} 岁（年龄差：{gap} 岁）")
        lines.append(f"- 风险等级：{risk}")
        if suggestion:
            lines.append(f"- 建议：{suggestion}")
        lines.append("")

    # 知识引用
    ktext = result.get("knowledge_text", "")
    if ktext:
        lines.append(ktext)

    return demo_prefix + "\n".join(lines).strip()


def _quality_line(result: dict) -> str:
    """统一数据质量展示：与 Excel/报告使用同一组字段。"""
    data = result.get("tool_results", {}).get("methylation_clock")
    if isinstance(data, dict):
        rows = [data]
    elif isinstance(data, list):
        rows = data
    else:
        return ""
    if not rows or not isinstance(rows[0], dict):
        return ""

    row = rows[0]
    parts = []
    grade = row.get("Data_Quality")
    coverage = row.get("CPG_Coverage")
    missing = row.get("Missing_CpGs")
    imputed = row.get("Imputed_CpGs")

    if grade:
        parts.append(f"等级 {grade}")
    if isinstance(coverage, (int, float)):
        parts.append(f"覆盖率 {coverage:.2%}")
    if isinstance(missing, (int, float)) and missing:
        parts.append(f"未检出 {int(missing)} 个位点")
    if isinstance(imputed, (int, float)) and imputed:
        parts.append(f"填充 {int(imputed)} 个值")

    if not parts:
        return ""
    return "数据质量：" + "，".join(parts)


def _demo_prefix(result: dict) -> str:
    """Demo 结果加显著提示，避免被误认为真实生物学年龄。"""
    data = result.get("tool_results", {}).get("methylation_clock")
    if isinstance(data, dict):
        rows = [data]
    elif isinstance(data, list):
        rows = data
    else:
        rows = []
    if any(isinstance(row, dict) and row.get("Is_Demo") for row in rows):
        return (
            "> ⚠️ **演示模式**：合成位点与合成模型，"
            "结果仅用于流程展示，不代表真实生物学年龄。\n\n"
        )
    return ""


# --------------------------------------------------------------------------
# 路由：历史记录
# --------------------------------------------------------------------------

@app.get("/history/{session_id}")
async def get_history(session_id: str):
    if session_id not in sessions:
        raise HTTPException(status_code=404, detail="Session not found")
    memory = sessions[session_id]
    return {
        "session_id": session_id,
        "turn_count": memory.turn_count,
        "is_compressed": memory.is_compressed,
        "context": memory.get_context(),
    }


# --------------------------------------------------------------------------
# 路由：用户反馈
# --------------------------------------------------------------------------

@app.post("/feedback")
async def feedback(
    session_id: str = Form(...),
    rating: str = Form(...),  # "positive" | "negative"
):
    if session_id not in sessions:
        raise HTTPException(status_code=404, detail="Session not found")
    memory = sessions[session_id]
    ok = memory.set_feedback(rating)
    if not ok:
        raise HTTPException(status_code=400, detail="No turn to rate")
    # 收集统计
    turn = memory.get_last_turn()
    get_metrics().record_feedback(rating)
    return {
        "ok": True,
        "rating": rating,
        "turn_type": turn.analysis_type if turn else None,
    }


# --------------------------------------------------------------------------
# 路由：监控指标
# --------------------------------------------------------------------------

@app.get("/metrics")
async def metrics_endpoint():
    """memory 后端返回 JSON；prometheus 后端返回原生文本。"""
    body, content_type = get_metrics().render()
    return Response(content=body, media_type=content_type)
