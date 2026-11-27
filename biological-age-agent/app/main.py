"""
FastAPI 应用入口 —— 生物学年龄预测 API + Agent Chat。
"""

import asyncio
import io
import logging
import time
import uuid
from pathlib import Path
from typing import Dict, Optional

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
)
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

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

TEMPLATES_DIR = Path(__file__).resolve().parent / "templates"
jinja_env = Environment(
    loader=FileSystemLoader(str(TEMPLATES_DIR)),
    auto_reload=False,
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


def _error_code_for(exc: Exception) -> tuple[int, str]:
    """把类型化异常映射为稳定的 HTTP 状态码 + 业务 code。"""
    if isinstance(exc, ConfirmationRequiredError):
        return 409, "CONFIRMATION_REQUIRED"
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
    )):
        return _classify_prediction_error(exc)
    if isinstance(exc, ValueError):
        return "输入数据不合法，请检查文件格式后重试。"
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
    new_id = uuid.uuid4().hex[:8]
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
            # 只记录类型与 request_id，不落异常详情，避免用户数据进日志
            logger.error(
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
):
    request_id = _new_request_id()
    t0 = time.time()
    try:
        memory = _get_session(session_id)
        current_sid = next(k for k, v in sessions.items() if v is memory)

        methylation_df = None
        existing_results = None
        if file and file.filename:
            content = await read_upload_limited(file)
            if len(content) > 0:
                df = read_input_file(content, file.filename)
                # 判断是否为预测结果文件（有 Predicted_Age 列）
                if "Predicted_Age" in df.columns:
                    existing_results = df.to_dict(orient="records")
                else:
                    methylation_df = df

        result = await orchestrator.run(
            user_input=message,
            methylation_data=methylation_df,
            memory=memory,
            existing_results=existing_results,
            questionnaire_store=questionnaire_store,
            fill_missing=fill_missing,
        )

        reply = _format_agent_reply(result, methylation_df is not None)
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
            "trace": result,
            "duration_ms": round(duration_ms, 1),
            "request_id": request_id,
        }

    except Exception as e:
        if _error_code_for(e)[0] >= 500:
            logger.error(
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
        return {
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
        }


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

    # LLM 报告优先
    llm_report = result.get("llm_report")
    if llm_report and result.get("report_source") == "llm":
        ktext = result.get("knowledge_text", "")
        reply = llm_report + ("\n\n" + ktext if ktext else "")
        return demo_prefix + reply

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
