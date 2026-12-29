"""Optional historical fixtures. Public CI downloads use separate directories."""
import os
from pathlib import Path
from unittest import SkipTest


Z9046 = "Z9046/Z_RADR_I_Z9046_20260317065928_O_DOR_SAD_CAP_FMT.bin.bz2"
Z9047 = "Z9047/Z_RADR_I_Z9047_20260317065837_O_DOR_SAD_CAP_FMT.bin.bz2"
Z9220 = "Z_RADR_I_Z9220_20230710160006_O_DOR_SA_CAP_FMT.bin.bz2"
Z9280 = "Z_RADR_I_Z9280_20250402034600_O_DOR-CUT_SAD_CAP_5_1_FMT.bin.bz2"
ZA202 = "Z_RADR_I_ZA202_20250819095753_O_DOR_YLD2-D_CAP_FMT.bin.bz2"
ZA460 = "Z_RADR_I_ZA460_20240808142000_O_DOR-XPD-CAP-FMT.BIN"


def require_archive(*parts):
    """Keep the original directory layout when no archive root is configured."""
    root = os.getenv("PYCWR_ARCHIVE_DIR") or Path(__file__).resolve().parents[2]
    path = Path(root).absolute().joinpath(*parts)
    if not path.exists():
        raise SkipTest(f"Missing historical sample: {path}")
    return path
