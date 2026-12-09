"""Named server-side providers; task snapshots never contain credentials."""
NODES = {'screen': '文献类型筛选', 'route': '分子胶机制路由', 'identity': 'IUPAC／身份提取',
         'fields': '活性／目标字段提取', 'csv_map': 'CSV 列识别', 'aliases': '同篇别名核对'}
DEFAULTS = {node: ('glm' if node in {'screen', 'csv_map', 'aliases'} else 'default') for node in NODES}


def glm_model(settings):
    models = [m.strip() for m in settings.glm_llm_model.split(',') if m.strip()]
    chosen = next((m for m in models if m.casefold() == 'glm-4.7-flash'), None)
    if chosen:
        return chosen
    if len(models) == 1:
        return models[0]
    raise ValueError('GLM_LLM_MODEL需包含GLM-4.7-Flash或填写单个模型名')


def validate_models(value=None):
    if value is None:
        return dict(DEFAULTS)
    if not isinstance(value, dict) or set(value) - set(NODES) or any(v not in {'default', 'glm'} for v in value.values()):
        raise ValueError('Agent模型配置仅允许已登记节点及default/glm服务')
    return {**DEFAULTS, **value}


def node_settings(settings, choices, node):
    if choices.get(node, 'default') != 'glm':
        return settings
    if not settings.glm_api_key or not settings.glm_base_url:
        raise ValueError('GLM节点缺少GLM_API_KEY或GLM_BASE_URL，请配置.env')
    url = settings.glm_base_url.strip().rstrip('/')
    if url.endswith('/chat/completions'):
        url = url[:-len('/chat/completions')]
    return settings.model_copy(update={'dashscope_api_key': settings.glm_api_key,
        'dashscope_base_url': url, 'llm_model_strong': glm_model(settings),
        'llm_api_mode': 'chat_completions'})
