import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")     # no window appears during the tests


@pytest.fixture(scope="session")
def example():
    """The example data shipped with the repository."""
    folder = ROOT / "examples"
    return str(folder / "starless_milkyway.fit"), str(folder / "starmask_milkyway.fit")
