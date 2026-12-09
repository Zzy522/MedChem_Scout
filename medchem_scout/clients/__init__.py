from .decimer_client import DecimerClient
from .opsin_client import OpsinClient
from .pubchem_client import PubChemClient

try:
	from .mineru_client import MinerUClient
except Exception:
	MinerUClient = None

try:
	from .paddleocr_vl_client import PaddleOCRVLClient
except Exception:
	PaddleOCRVLClient = None

try:
	from .llm_client import QwenLLMClient
except Exception:
	QwenLLMClient = None

__all__ = [
	"DecimerClient",
	"OpsinClient",
	"PubChemClient",
]

if PaddleOCRVLClient is not None:
	__all__.append("PaddleOCRVLClient")

if MinerUClient is not None:
	__all__.append("MinerUClient")

if QwenLLMClient is not None:
	__all__.append("QwenLLMClient")
