"""Make the lib/ package importable from numbered scripts and tests."""
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]  # publication_analysis/
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

