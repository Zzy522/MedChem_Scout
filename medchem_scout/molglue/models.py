"""Named server-side providers; task snapshots never contain credentials."""
NODES = {'screen': 'Article type screening', 'route': 'Molecular glue mechanism routing', 'identity': 'IUPAC / identity extraction',
         'fields': 'Activity / target field extraction', 'csv_map': 'CSV column identification', 'aliases': 'Within-article alias checking'}
DEFAULTS = {node: ('glm' if node in {'screen', 'csv_map', 'aliases'} else 'default') for node in NODES}


def glm_model(settings):
    models = [m.strip() for m in settings.glm_llm_model.split(',') if m.strip()]
    chosen = next((m for m in models if m.casefold() == 'glm-4.7-flash'), None)
    if chosen:
        return chosen
    if len(models) == 1:
        return models[0]
    raise ValueError('GLM_LLM_MODEL must include GLM-4.7-Flash or contain a single model name')


def validate_models(value=None):
    if value is None:
        return dict(DEFAULTS)
    if not isinstance(value, dict) or set(value) - set(NODES) or any(v not in {'default', 'glm'} for v in value.values()):
        raise ValueError('Agent model settings allow only registered nodes and default / glm services')
    return {**DEFAULTS, **value}


def node_settings(settings, choices, node):
    if choices.get(node, 'default') != 'glm':
        return settings
    if not settings.glm_api_key or not settings.glm_base_url:
        raise ValueError('GLM node is missing GLM_API_KEY or GLM_BASE_URL; configure .env')
    url = settings.glm_base_url.strip().rstrip('/')
    if url.endswith('/chat/completions'):
        url = url[:-len('/chat/completions')]
    return settings.model_copy(update={'dashscope_api_key': settings.glm_api_key,
        'dashscope_base_url': url, 'llm_model_strong': glm_model(settings),
        'llm_api_mode': 'chat_completions'})
