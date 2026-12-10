from __future__ import annotations



import json

import re

import threading

import time as time_module

import uuid
from contextlib import nullcontext
from datetime import datetime

from pathlib import Path

from typing import Any, Callable



from openai import OpenAI, DefaultHttpxClient


from medchem_scout.config.settings import Settings





from medchem_scout.scout.slots import budgeted

class QwenLLMClient:

    def __init__(

        self,

        settings: Settings,

        should_abort: Callable[[], bool] | None = None,
        request_context=None,
        on_rate_limit=None,
    ):

        self.settings = settings

        self.client = OpenAI(
            api_key=settings.dashscope_api_key,
            base_url=settings.dashscope_base_url,
            # chat_with_retry owns retry accounting; avoid hidden SDK retries.
            max_retries=0,
            http_client=DefaultHttpxClient(trust_env=not settings.bypass_system_proxy),
        )
        self._should_abort = should_abort
        self._request_context = request_context
        self._on_rate_limit = on_rate_limit
        self._log_enabled = bool(settings.llm_log_enabled)

        self._log_file: Path | None = None

        # Thread-local log context prevents parallel structure/activity branches from overwriting each other's set_log_context.

        self._log_context_local = threading.local()

        self._log_lock = threading.Lock()



        if self._log_enabled:

            self._log_file = self._build_default_log_file()



    def set_log_file(self, log_file: str | Path | None) -> None:

        if not self._log_enabled:

            return

        if log_file is None:

            self._log_file = self._build_default_log_file()

            return

        path = Path(log_file)

        if not path.is_absolute():

            path = Path.cwd() / path

        path.parent.mkdir(parents=True, exist_ok=True)

        self._log_file = path



    def get_log_file(self) -> str:

        return str(self._log_file) if self._log_file is not None else ""



    def set_log_context(self, context: dict[str, Any] | None = None, **kwargs: Any) -> None:

        merged: dict[str, Any] = {}

        if context:

            merged.update(context)

        if kwargs:

            merged.update(kwargs)

        self._log_context_local.value = merged



    def _build_default_log_file(self) -> Path:

        log_dir = Path(self.settings.llm_log_dir)

        if not log_dir.is_absolute():

            log_dir = Path.cwd() / log_dir

        log_dir.mkdir(parents=True, exist_ok=True)

        filename = f"llm_{datetime.utcnow().strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:8]}.jsonl"

        return log_dir / filename



    def _emit_log(self, payload: dict[str, Any], log_context: dict[str, Any] | None = None) -> None:

        if not self._log_enabled:

            return

        if self._log_file is None:

            self._log_file = self._build_default_log_file()



        record = {

            "timestamp": datetime.utcnow().isoformat() + "Z",

            **payload,

        }

        context_merged: dict[str, Any] = {}

        thread_context = getattr(self._log_context_local, "value", None)

        if thread_context:

            context_merged.update(thread_context)

        if log_context:

            context_merged.update(log_context)

        if context_merged:

            record["context"] = context_merged



        try:

            line = json.dumps(record, ensure_ascii=False)

            with self._log_lock:

                self._log_file.parent.mkdir(parents=True, exist_ok=True)

                with self._log_file.open("a", encoding="utf-8") as fp:

                    fp.write(line + "\n")

        except Exception:

            # Logging must never break extraction flow.

            return



    @budgeted
    def chat(
        self,

        prompt: str,

        system_prompt: str = "",

        model: str | None = None,

        timeout: float | None = None,

        temperature: float | None = None,

        log_context: dict[str, Any] | None = None,

    ) -> str:

        if self._should_abort and self._should_abort():

            raise InterruptedError("LLM call interrupted by user")

        model_name = model or self.settings.llm_model_strong

        effective_temperature = self.settings.llm_temperature if temperature is None else temperature

        # Use the settings timeout unless explicitly supplied by the caller.

        effective_timeout = timeout if timeout is not None else self.settings.llm_timeout_seconds

        messages: list[dict[str, str]] = []

        if system_prompt:

            messages.append({"role": "system", "content": system_prompt})

        messages.append({"role": "user", "content": prompt})



        request_id = uuid.uuid4().hex

        start_ts = time_module.perf_counter()

        api_mode = str(getattr(self.settings, "llm_api_mode", "chat_completions") or "chat_completions").strip().lower()
        if api_mode == "responses":
            request: dict[str, Any] = {
                "model": model_name,
                "input": prompt,
                "stream": False,
                "timeout": effective_timeout,
            }
            if system_prompt:
                request["instructions"] = system_prompt
            completion = self.client.responses.create(**request)
            content = getattr(completion, "output_text", "") or ""
        elif api_mode == "chat_completions":
            use_stream = bool(getattr(self.settings, "llm_stream", False))
            completion = self.client.chat.completions.create(
                model=model_name,
                messages=messages,
                temperature=effective_temperature,
                timeout=effective_timeout,
                stream=use_stream,
            )
            if use_stream:
                chunks: list[str] = []
                last_chunk: Any | None = None
                for chunk in completion:
                    last_chunk = chunk
                    choices = getattr(chunk, "choices", None) or []
                    if not choices:
                        continue
                    delta = getattr(choices[0], "delta", None)
                    piece = getattr(delta, "content", None) if delta is not None else None
                    if piece:
                        chunks.append(str(piece))
                content = "".join(chunks)
                completion = last_chunk
            else:
                content = completion.choices[0].message.content or ""
        else:
            raise ValueError(f"Unsupported LLM_API_MODE: {api_mode}")
        latency_ms = round((time_module.perf_counter() - start_ts) * 1000.0, 3)
        usage: dict[str, Any] | None = None
        try:
            _usage = getattr(completion, "usage", None)
            if _usage is not None:
                usage = {
                    "prompt_tokens": getattr(_usage, "prompt_tokens", None) or getattr(_usage, "input_tokens", None),
                    "completion_tokens": getattr(_usage, "completion_tokens", None) or getattr(_usage, "output_tokens", None),
                    "total_tokens": getattr(_usage, "total_tokens", None),
                }
        except Exception:

            usage = None

        self._emit_log(

            {

                "event": "response_create" if api_mode == "responses" else "chat_completion",
                "request_id": request_id,
                "model": model_name,
                "api_mode": api_mode,
                "stream": bool(getattr(self.settings, "llm_stream", False)),
                "temperature": effective_temperature,

                "timeout": effective_timeout,

                "system_prompt": system_prompt,

                "user_prompt": prompt,

                "response_text": content,

                "latency_ms": latency_ms,

                "usage": usage,

            },

            log_context=log_context,

        )

        return content



    def chat_with_retry(

        self,

        prompt: str,

        system_prompt: str = "",

        model: str | None = None,

        timeout: float | None = None,

        temperature: float | None = None,

        log_context: dict[str, Any] | None = None,

        max_retries: int | None = None,

    ) -> str:

        """Call chat with exponential-backoff retries.
Retry only timeout, connection, rate-limit and server errors. Raise parameter, permission and content-moderation errors immediately.
Return the LLM response text."""

        effective_max_retries = max_retries if max_retries is not None else self.settings.llm_max_retries

        last_error: Exception | None = None

        retry_count = 0



        for attempt in range(effective_max_retries + 1):

            try:

                with self._request_context() if self._request_context else nullcontext():
                    try:
                        content = self.chat(
                            prompt=prompt, system_prompt=system_prompt, model=model,
                            timeout=timeout, temperature=temperature, log_context=log_context,
                        )
                    except Exception as exc:
                        if self._on_rate_limit and getattr(exc, 'status_code', None) == 429:
                            self._on_rate_limit(exc)
                        raise
                if attempt > 0:

                    self._emit_log(

                        {

                            "event": "llm_retry_success",

                            "attempt": attempt,

                            "total_retries": attempt,

                        },

                        log_context=log_context,

                    )

                return content

            except Exception as exc:

                last_error = exc

                error_name = type(exc).__name__

                # Retry timeouts, connection failures, rate limits and server errors.

                is_retryable = getattr(exc, 'status_code', None) == 429 or any(
                    token in error_name.lower()

                    for token in ("timeout", "connection", "rate", "server", "overloaded")

                )

                if not is_retryable:

                    raise



                if attempt < effective_max_retries:

                    retry_count = attempt + 1

                    delay = self.settings.llm_retry_backoff_base ** attempt

                    self._emit_log(

                        {

                            "event": "llm_retry",

                            "attempt": retry_count,

                            "max_retries": effective_max_retries,

                            "delay_seconds": round(delay, 3),

                            "error": str(exc)[:300],

                        },

                        log_context=log_context,

                    )

                    deadline = time_module.monotonic() + delay
                    while time_module.monotonic() < deadline:
                        if self._should_abort and self._should_abort():
                            raise InterruptedError('LLM retry interrupted')
                        time_module.sleep(min(0.2, max(0, deadline - time_module.monotonic())))
                    continue



        # All retries exhausted.

        raise RuntimeError(

            f"LLM call failed after {retry_count} retries: {last_error}"

        ) from last_error



    def ask_json(

        self,

        prompt: str,

        system_prompt: str = "",

        model: str | None = None,

        timeout: float | None = None,

        temperature: float | None = None,

        log_context: dict[str, Any] | None = None,

    ) -> dict[str, Any]:

        model_name = model or self.settings.llm_model_strong

        effective_temperature = self.settings.llm_temperature if temperature is None else temperature

        # Use chat_with_retry for timeout and retry handling.

        start_ts = time_module.perf_counter()

        text = self.chat_with_retry(

            prompt=prompt,

            system_prompt=system_prompt,

            model=model_name,

            timeout=timeout,

            temperature=temperature,

            log_context=log_context,

        )

        parsed = self._parse_json(text)

        latency_ms = round((time_module.perf_counter() - start_ts) * 1000.0, 3)

        self._emit_log(

            {

                "event": "ask_json_parse",

                "model": model_name,

                "temperature": effective_temperature,

                "timeout": timeout,

                "system_prompt": system_prompt,

                "user_prompt": prompt,

                "raw_response": text,

                "parse_error": "" if parsed is not None else "json_not_found",

                "parsed_json": parsed,

                "latency_ms": latency_ms,

            },

            log_context=log_context,

        )

        if parsed is not None:

            return parsed

        return {"raw_text": text, "parse_error": "json_not_found"}



    @staticmethod

    def _repair_json_text(text: str) -> str:

        """Repair common LLM JSON syntax errors without changing meaning."""

        # Remove trailing commas before closing array/object delimiters.

        text = re.sub(r",\s*(\]|\})", r"\1", text)

        # Remove stray leading commas after opening array/object delimiters.

        text = re.sub(r"(\[|\{)\s*,", r"\1", text)

        return text



    @staticmethod

    def _parse_json(text: str) -> dict[str, Any] | None:

        text = QwenLLMClient._repair_json_text(text.strip())

        if not text:

            return None



        try:

            maybe = json.loads(text)

            if isinstance(maybe, dict):

                return maybe

            if isinstance(maybe, list):

                # Unwrap an array containing a single columns+rows object to fix

                # loss of data when [{columns:..., rows:...}] is incorrectly wrapped.

                if len(maybe) == 1 and isinstance(maybe[0], dict) and "columns" in maybe[0] and "rows" in maybe[0]:

                    return maybe[0]

                # Wrap other arrays of objects as an activities object.

                return {"activities": maybe}

        except Exception:

            pass



        code_block = re.search(r"```json\s*(\{.*?\})\s*```", text, re.DOTALL)

        if code_block:

            try:

                maybe = json.loads(code_block.group(1))

                if isinstance(maybe, dict):

                    return maybe

            except Exception:

                pass



        first = text.find("{")

        last = text.rfind("}")

        if first >= 0 and last > first:

            candidate = text[first : last + 1]

            try:

                maybe = json.loads(candidate)

                if isinstance(maybe, dict):

                    return maybe

            except Exception:

                return None

        return None

