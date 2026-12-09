"""Start the local MolGlueDB web workbench."""
import sys
from pathlib import Path
if __name__ == '__main__':
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from medchem_scout.web.server import main
    main()
