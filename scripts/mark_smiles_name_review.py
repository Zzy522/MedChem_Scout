"""Mark same-structure/different-name records without editing the input CSV."""
import sys
from pathlib import Path
if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from medchem_scout.molglue.cli import main
    sys.argv.insert(1, 'review-csv')
    raise SystemExit(main())
