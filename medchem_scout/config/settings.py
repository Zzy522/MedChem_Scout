from __future__ import annotations

from pathlib import Path

from pydantic import AliasChoices, Field
from pydantic_settings import BaseSettings, SettingsConfigDict

PROJECT_ROOT = Path(__file__).resolve().parents[2]


class Settings(BaseSettings):
    model_config = SettingsConfigDict(
        env_file=str(PROJECT_ROOT / ".env"),
        env_file_encoding="utf-8",
        extra="ignore",
    )

    # LLM 与基础连接配置。
    glm_api_key: str = Field(default='', validation_alias='GLM_API_KEY')
    glm_base_url: str = Field(default='', validation_alias='GLM_BASE_URL')
    glm_llm_model: str = Field(default='GLM-4.7-flash', validation_alias='GLM_LLM_MODEL')
    dashscope_api_key: str = Field(
        default="",
        validation_alias=AliasChoices("DASHSCOPE_API_KEY", "OPENAI_API_KEY"),
    )
    dashscope_base_url: str = Field(
        default="https://dashscope.aliyuncs.com/compatible-mode/v1",
        validation_alias=AliasChoices("DASHSCOPE_BASE_URL", "OPENAI_API_BASE"),
    )
    llm_model_strong: str = Field(
        default="deepseek-v4-flash",
        validation_alias=AliasChoices("LLM_MODEL_STRONG", "LLM_MODEL", "QWEN_MODEL"),
    )
    llm_model_long_context: str = Field(
        default="",
        validation_alias=AliasChoices("LLM_MODEL_LONG_CONTEXT"),
    )
    vlm_model: str = Field(default='deepseek-flash', validation_alias='VLM_MODEL')
    bypass_system_proxy: bool = Field(default=True, validation_alias='BYPASS_SYSTEM_PROXY')

    llm_api_mode: str = Field(
        default="chat_completions",
        validation_alias=AliasChoices("LLM_API_MODE"),
    )
    llm_stream: bool = Field(default=False, validation_alias=AliasChoices("LLM_STREAM"))
    tokenhub_api_key: str = Field(
        default="",
        validation_alias=AliasChoices("TOKENHUB_API_KEY"),
    )
    tokenhub_base_url: str = Field(
        default="https://tokenhub.tencentmaas.com/v1",
        validation_alias=AliasChoices("TOKENHUB_BASE_URL"),
    )
    gpugeek_api_key: str = Field(
        default="",
        validation_alias=AliasChoices("GPUGEEK_API_KEY"),
    )
    gpugeek_base_url: str = Field(
        default="https://api.gpugeek.com/v1",
        validation_alias=AliasChoices("GPUGEEK_BASE_URL"),
    )
    llm_temperature: float = 0.0
    llm_temperature_classification: float = Field(
        default=0.0,
        validation_alias=AliasChoices("LLM_TEMPERATURE_CLASSIFICATION"),
    )
    llm_temperature_activity: float = Field(
        default=0.0,
        validation_alias=AliasChoices("LLM_TEMPERATURE_ACTIVITY"),
    )
    page_scope_temperature: float = Field(
        default=0.0,
        validation_alias=AliasChoices("PAGE_SCOPE_TEMPERATURE"),
    )
    llm_log_enabled: bool = Field(
        default=True,
        validation_alias=AliasChoices("LLM_LOG_ENABLED"),
    )
    llm_log_dir: str = Field(
        default=str(PROJECT_ROOT / "logs" / "llm"),
        validation_alias=AliasChoices("LLM_LOG_DIR"),
    )

    # 分类阶段阈值与结构路由配置。
    classification_intro_threshold: float = Field(
        default=0.72,
        validation_alias=AliasChoices("CLASSIFICATION_INTRO_THRESHOLD"),
    )
    opsin_jar_path: str = Field(
        default="opsin-cli-2.9.0-jar-with-dependencies.jar",
        validation_alias=AliasChoices("OPSIN_JAR_PATH"),
    )
    decimer_enabled: bool = Field(
        default=False,
        validation_alias=AliasChoices("DECIMER_ENABLED"),
    )

    # 解析与提取主流程配置。
    parser_backend: str = Field(default="mineru", validation_alias=AliasChoices("PARSER_BACKEND"))
    pipeline_mode: str = Field(
        default="binding_only",
        validation_alias=AliasChoices("PIPELINE_MODE"),
    )
    activity_headers_csv: str = Field(
        default="IC50,DC50,EC50,Ki,Kd,Dmax,GI50,T1/2",
        validation_alias=AliasChoices("ACTIVITY_HEADERS"),
    )
    activity_candidate_top_k: int = Field(
        default=200,
        validation_alias=AliasChoices("ACTIVITY_CANDIDATE_TOP_K"),
    )
    activity_full_document_once: bool = Field(
        default=True,
        validation_alias=AliasChoices("ACTIVITY_FULL_DOCUMENT_ONCE"),
    )
    activity_full_document_max_chars: int = Field(
        default=260000,
        validation_alias=AliasChoices("ACTIVITY_FULL_DOCUMENT_MAX_CHARS"),
    )
    activity_full_document_block_max_chars: int = Field(
        default=16000,
        validation_alias=AliasChoices("ACTIVITY_FULL_DOCUMENT_BLOCK_MAX_CHARS"),
    )
    activity_enable_multimodal: bool = Field(
        default=False,
        validation_alias=AliasChoices("ACTIVITY_ENABLE_MULTIMODAL"),
    )
    activity_candidate_mode: str = Field(
        default="score_positive",
        validation_alias=AliasChoices("ACTIVITY_CANDIDATE_MODE"),
    )
    activity_candidate_min_score: int = Field(
        default=1,
        validation_alias=AliasChoices("ACTIVITY_CANDIDATE_MIN_SCORE"),
    )
    activity_candidate_max_blocks: int = Field(
        default=20,
        validation_alias=AliasChoices("ACTIVITY_CANDIDATE_MAX_BLOCKS"),
    )
    activity_block_text_max_chars: int = Field(
        default=15000,
        validation_alias=AliasChoices("ACTIVITY_BLOCK_TEXT_MAX_CHARS"),
    )
    activity_table_chunk_rows: int = Field(
        default=30,
        validation_alias=AliasChoices("ACTIVITY_TABLE_CHUNK_ROWS"),
    )
    activity_table_preprocess_csv: bool = Field(
        default=True,
        validation_alias=AliasChoices("ACTIVITY_TABLE_PREPROCESS_CSV"),
    )
    activity_table_row_validate: bool = Field(
        default=True,
        validation_alias=AliasChoices("ACTIVITY_TABLE_ROW_VALIDATE"),
    )
    activity_table_row_retry_max: int = Field(
        default=200,
        validation_alias=AliasChoices("ACTIVITY_TABLE_ROW_RETRY_MAX"),
    )
    # 表格强化：在活性提取 prompt 末尾追加所有表格的结构化摘要，
    # 强制 LLM 逐表核对完整性，避免表格数据被段落淹没而遗漏。
    # 仅在 full_document 模式下生效（默认开启）。
    activity_table_boost: bool = Field(
        default=True,
        validation_alias=AliasChoices("ACTIVITY_TABLE_BOOST"),
    )

    page_scope_enabled: bool = Field(
        default=True,
        validation_alias=AliasChoices("PAGE_SCOPE_ENABLED"),
    )
    page_scope_expand_pages: int = Field(
        default=1,
        validation_alias=AliasChoices("PAGE_SCOPE_EXPAND_PAGES"),
    )
    page_scope_max_excerpt_chars: int = Field(
        default=800,
        validation_alias=AliasChoices("PAGE_SCOPE_MAX_EXCERPT_CHARS"),
    )
    page_stitch_max_blocks: int = Field(
        default=6,
        validation_alias=AliasChoices("PAGE_STITCH_MAX_BLOCKS"),
    )
    page_stitch_max_chars: int = Field(
        default=4000,
        validation_alias=AliasChoices("PAGE_STITCH_MAX_CHARS"),
    )

    # IUPAC LLM 并发控制：正整数=最大并发数, 0=全并发(不限制), -1=串行
    iupac_llm_concurrency: int = Field(
        default=5,
        validation_alias=AliasChoices("IUPAC_LLM_CONCURRENCY"),
    )

    # 研究类型标签：用于分类、路由和提示词允许标签。
    article_type_labels_csv: str = Field(
        default="degrader,unknown",
        validation_alias=AliasChoices("ARTICLE_TYPE_LABELS"),
    )

    # ── 优化控制项 ──
    # 跳过活性证据句输出，节约 token 消耗和响应延迟
    skip_activity_context: bool = Field(
        default=False,
        validation_alias=AliasChoices("SKIP_ACTIVITY_CONTEXT"),
    )
    # page_scope confidence 低于此值时跳过对应章节的 LLM 提取
    page_scope_confidence_threshold: float = Field(
        default=0.3,
        validation_alias=AliasChoices("PAGE_SCOPE_CONFIDENCE_THRESHOLD"),
    )

    # SMILES 补全控制：在 merge 后尝试补全缺失 SMILES 的化合物
    smiles_backfill_enabled: bool = Field(
        default=True,
        validation_alias=AliasChoices("SMILES_BACKFILL_ENABLED"),
    )

    # LLM 智能重匹配：在 merge_records 后使用 LLM 修复 PDF 字体编码产物导致的结构↔活性错配
    llm_smart_rematch_enabled: bool = Field(
        default=True,
        validation_alias=AliasChoices("LLM_SMART_REMATCH_ENABLED"),
    )

    # ── LLM 调用超时与重试 ──
    # 单次 LLM 调用超时（秒），防止长 pipeline 静默卡死
    llm_timeout_seconds: float = Field(
        default=120.0,
        validation_alias=AliasChoices("LLM_TIMEOUT_SECONDS"),
    )
    # 最大重试次数（仅对超时/连接/限流类错误重试）
    llm_max_retries: int = Field(
        default=2,
        validation_alias=AliasChoices("LLM_MAX_RETRIES"),
    )
    # 指数退避基数（秒），第 n 次重试延迟 = base^n 秒
    llm_retry_backoff_base: float = Field(
        default=2.0,
        validation_alias=AliasChoices("LLM_RETRY_BACKOFF_BASE"),
    )

    # ── 子进程超时 ──
    # run_staged_structure_resolution 等子进程调用的最大执行时间（秒），
    # 防止 OPSIN/Java 卡死或网络问题导致批处理无限挂起。
    # 默认 3600 秒（1 小时），可通过 SUBPROCESS_TIMEOUT_SECONDS 覆盖。
    subprocess_timeout_seconds: float = Field(
        default=3600.0,
        validation_alias=AliasChoices("SUBPROCESS_TIMEOUT_SECONDS"),
    )

    # ── PDF 字体 CMap 编码修复开关 ──
    # 控制 L1 正则自动修复 "(4e15)→(4-15)" 和 L4 模糊匹配 "_norm_key_fuzzy"
    # 默认开启；如果怀疑产生误改，可设为 false 关闭
    enable_pdf_cmap_fix: bool = Field(
        default=True,
        validation_alias=AliasChoices("ENABLE_PDF_CMAP_FIX"),
    )

    # ── 消融实验模式 ──
    # 开启后在各关键节点输出 checkpoint 快照 (CP-A 到 CP-E)，
    # 用于模块消融实验分析各子模块对 SMILES 分辨率的贡献
    ablation_mode_enabled: bool = Field(
        default=False,
        validation_alias=AliasChoices("ABLATION_MODE_ENABLED"),
    )

    # 其它 OCR / 输出控制项。
    decimer_max_images: int = Field(
        default=20,
        validation_alias=AliasChoices("DECIMER_MAX_IMAGES"),
    )

    output_root: Path = Field(default=PROJECT_ROOT / "runs")
    enable_intermediate_dump: bool = Field(
        default=True,
        validation_alias=AliasChoices("ENABLE_INTERMEDIATE_DUMP"),
    )

    paddle_job_url: str = Field(
        default="https://paddleocr.aistudio-app.com/api/v2/ocr/jobs",
        validation_alias=AliasChoices("PaddleORC_JOB_URL", "PADDLEOCR_JOB_URL"),
    )
    paddle_token: str = Field(
        default="",
        validation_alias=AliasChoices("PaddleORC_TOKEN_API_KEY", "PADDLEOCR_TOKEN_API_KEY"),
    )
    paddle_model: str = Field(
        default="PaddleOCR-VL-1.5",
        validation_alias=AliasChoices("PaddleORC_MODEL", "PADDLEOCR_MODEL"),
    )
    paddle_poll_interval_seconds: float = Field(
        default=3.0,
        validation_alias=AliasChoices("PADDLE_POLL_INTERVAL_SECONDS"),
    )
    paddle_timeout_seconds: int = Field(
        default=900,
        validation_alias=AliasChoices("PADDLE_TIMEOUT_SECONDS"),
    )

    mineru_api_key: str = Field(
        default="",
        validation_alias=AliasChoices("MinerU_API_KEY", "MINERU_API_KEY"),
    )
    mineru_upload_url: str = Field(
        default="https://mineru.net/api/v4/file-urls/batch",
        validation_alias=AliasChoices("MINERU_UPLOAD_URL"),
    )
    mineru_status_url_template: str = Field(
        default="https://mineru.net/api/v4/extract-results/batch/{batch_id}",
        validation_alias=AliasChoices("MINERU_STATUS_URL_TEMPLATE"),
    )
    mineru_model_version: str = Field(
        default="vlm",
        validation_alias=AliasChoices("MINERU_MODEL_VERSION"),
    )
    mineru_poll_interval_seconds: float = Field(
        default=5.0,
        validation_alias=AliasChoices("MINERU_POLL_INTERVAL_SECONDS"),
    )
    mineru_timeout_seconds: int = Field(
        default=900,
        validation_alias=AliasChoices("MINERU_TIMEOUT_SECONDS"),
    )

    @property
    def activity_headers(self) -> list[str]:
        """活性候选词头的默认列表，用于未知类型或兜底场景。"""
        headers = [h.strip() for h in self.activity_headers_csv.split(",") if h.strip()]
        return headers or ["IC50", "EC50"]

    @property
    def article_type_labels(self) -> list[str]:
        """标准研究类型标签，供分类提示词和归一化逻辑使用。"""
        labels = [h.strip().lower() for h in self.article_type_labels_csv.split(",") if h.strip().lower() in {"degrader", "unknown"}]
        return list(dict.fromkeys(labels + ["unknown"])) if labels else ["degrader", "unknown"]


settings = Settings()
