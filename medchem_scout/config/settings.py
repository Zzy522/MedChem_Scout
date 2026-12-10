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

    # LLM and basic connection settings.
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

    # Classification thresholds and structure routing.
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

    # Main parsing and extraction settings.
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
    # Table enhancement appends structured summaries of all tables to the activity prompt.
    # and requires the LLM to check each table, preventing prose from obscuring table data.
    # Applies only in full_document mode; enabled by default.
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

    # IUPAC LLM concurrency: positive integer = maximum requests, 0 = unlimited, -1 = sequential.
    iupac_llm_concurrency: int = Field(
        default=5,
        validation_alias=AliasChoices("IUPAC_LLM_CONCURRENCY"),
    )

    # Research-type labels allowed in classification, routing and prompts.
    article_type_labels_csv: str = Field(
        default="degrader,unknown",
        validation_alias=AliasChoices("ARTICLE_TYPE_LABELS"),
    )

    # Optimization controls
    # Omit activity evidence sentences to reduce token use and response latency.
    skip_activity_context: bool = Field(
        default=False,
        validation_alias=AliasChoices("SKIP_ACTIVITY_CONTEXT"),
    )
    # Skip LLM extraction for sections whose page_scope confidence is below this threshold.
    page_scope_confidence_threshold: float = Field(
        default=0.3,
        validation_alias=AliasChoices("PAGE_SCOPE_CONFIDENCE_THRESHOLD"),
    )

    # SMILES backfill: try to resolve compounds still missing SMILES after merging.
    smiles_backfill_enabled: bool = Field(
        default=True,
        validation_alias=AliasChoices("SMILES_BACKFILL_ENABLED"),
    )

    # LLM rematching after merge_records repairs structure/activity mismatches caused by PDF font encoding.
    llm_smart_rematch_enabled: bool = Field(
        default=True,
        validation_alias=AliasChoices("LLM_SMART_REMATCH_ENABLED"),
    )

    # LLM timeouts and retries
    # Timeout in seconds for each LLM call, preventing silent stalls in long pipelines.
    llm_timeout_seconds: float = Field(
        default=120.0,
        validation_alias=AliasChoices("LLM_TIMEOUT_SECONDS"),
    )
    # Maximum retries, limited to timeout, connection and rate-limit errors.
    llm_max_retries: int = Field(
        default=2,
        validation_alias=AliasChoices("LLM_MAX_RETRIES"),
    )
    # Exponential backoff base in seconds; retry n waits base**n seconds.
    llm_retry_backoff_base: float = Field(
        default=2.0,
        validation_alias=AliasChoices("LLM_RETRY_BACKOFF_BASE"),
    )

    # Subprocess timeout
    # Maximum duration in seconds for subprocesses such as run_staged_structure_resolution,
    # preventing stalled OPSIN/Java processes or network failures from hanging a batch indefinitely.
    # Defaults to 3600 seconds (one hour); override with SUBPROCESS_TIMEOUT_SECONDS.
    subprocess_timeout_seconds: float = Field(
        default=3600.0,
        validation_alias=AliasChoices("SUBPROCESS_TIMEOUT_SECONDS"),
    )

    # PDF font CMap repair switch
    # Controls L1 regex repair of (4e15)->(4-15) and L4 fuzzy matching through _norm_key_fuzzy.
    # Enabled by default; set false if incorrect repairs are suspected.
    enable_pdf_cmap_fix: bool = Field(
        default=True,
        validation_alias=AliasChoices("ENABLE_PDF_CMAP_FIX"),
    )

    # Ablation mode
    # When enabled, export CP-A through CP-E snapshots at key stages
    # to analyze each module's contribution to SMILES resolution.
    ablation_mode_enabled: bool = Field(
        default=False,
        validation_alias=AliasChoices("ABLATION_MODE_ENABLED"),
    )

    # Other OCR and output controls.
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
        """Default activity-candidate prefixes for unknown types and fallback cases."""
        headers = [h.strip() for h in self.activity_headers_csv.split(",") if h.strip()]
        return headers or ["IC50", "EC50"]

    @property
    def article_type_labels(self) -> list[str]:
        """Standard research-type labels for classification prompts and normalization."""
        labels = [h.strip().lower() for h in self.article_type_labels_csv.split(",") if h.strip().lower() in {"degrader", "unknown"}]
        return list(dict.fromkeys(labels + ["unknown"])) if labels else ["degrader", "unknown"]


settings = Settings()
