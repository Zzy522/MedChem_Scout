"""Run auditable WB/proteomics extraction from existing MinerU archives."""
import sys
from pathlib import Path

if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from medchem_scout.vision.cli import main
    raise SystemExit(main())
