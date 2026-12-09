from types import SimpleNamespace

from medchem_scout.clients.llm_client import QwenLLMClient


class DummySettings:
    dashscope_api_key = "test"
    dashscope_base_url = "http://localhost/v1"
    llm_log_enabled = False
    llm_log_dir = "logs"
    llm_model_strong = "model"
    llm_temperature = 0.0
    llm_timeout_seconds = 30.0
    llm_api_mode = "chat_completions"
    llm_stream = False


def client_without_init(api_mode: str):
    instance = object.__new__(QwenLLMClient)
    settings = DummySettings()
    settings.llm_api_mode = api_mode
    instance.settings = settings
    instance._should_abort = None
    instance._log_enabled = False
    instance._log_file = None
    return instance


def test_chat_completions_adapter():
    instance = client_without_init("chat_completions")
    completion = SimpleNamespace(
        choices=[SimpleNamespace(message=SimpleNamespace(content="ok"))],
        usage=SimpleNamespace(prompt_tokens=2, completion_tokens=1, total_tokens=3),
    )
    instance.client = SimpleNamespace(
        chat=SimpleNamespace(completions=SimpleNamespace(create=lambda **kwargs: completion))
    )
    assert instance.chat("hello") == "ok"


def test_responses_adapter():
    instance = client_without_init("responses")
    completion = SimpleNamespace(
        output_text="ok",
        usage=SimpleNamespace(input_tokens=2, output_tokens=1, total_tokens=3),
    )
    instance.client = SimpleNamespace(
        responses=SimpleNamespace(create=lambda **kwargs: completion)
    )
    assert instance.chat("hello", system_prompt="system") == "ok"


def test_streaming_chat_completions_adapter():
    instance = client_without_init("chat_completions")
    instance.settings.llm_stream = True
    stream = iter([
        SimpleNamespace(choices=[SimpleNamespace(delta=SimpleNamespace(content="o"))]),
        SimpleNamespace(choices=[SimpleNamespace(delta=SimpleNamespace(content="k"))]),
    ])
    instance.client = SimpleNamespace(
        chat=SimpleNamespace(completions=SimpleNamespace(create=lambda **kwargs: stream))
    )
    assert instance.chat("hello") == "ok"
