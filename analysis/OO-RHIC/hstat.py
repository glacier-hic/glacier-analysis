"""analysis/OO-RHIC/hstat.py -- moved to analysis/common/hstat.py (GLACIER step 4(a)); this name
stays for the scripts and notebooks that import it: `import hstat` gives common.hstat."""
import sys
from pathlib import Path

if str(Path(__file__).resolve().parents[1]) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import hstat as _hstat  # noqa: E402

sys.modules[__name__] = _hstat
