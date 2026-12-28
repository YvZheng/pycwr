"""Fetch the three pinned, publicly archived CINRAD volumes for CI."""
import hashlib
from pathlib import Path
import sys
import urllib.request


SAMPLES = (
    ("eastwind2000/radar_analysis/a251c222b6fa28ac482da3c795808934bf511320/data/"
     "Z_RADR_I_Z9200_20140508123000_O_DOR_SA_CAP.bin",
     "87fded0ea6f1f34412cb1788d5d5ff73c955712ba52cf3e38ea36c585d4fb483"),
    ("uniquezhiyuan/PyRadar/f34cec2159539f44bf056b0ce6f79960cad7b3da/"
     "Z_RADR_I_Z9250_20160701001000_O_DOR_SA_CAP.bin",
     "0ce6f3fd416dbed2b297f4bd7574152115efc8808030508da73f3f0ab5a3330e"),
    ("Nameless-Fan/CINRAD2NEXRAD/e2e84ff12438ed4db7fbdad668aae8ac1ce446f9/"
     "Z_RADR_I_ZG170_20260329064800_O_DOR_YTD2_CAP_FMT.bin.bz2",
     "95530179888ad2c1de7caee56c9ff3a6f8d0793709db28382de20565bc321038"),
)


def main(directory):
    directory.mkdir(parents=True, exist_ok=True)
    for source, checksum in SAMPLES:
        path = directory / Path(source).name
        with urllib.request.urlopen("https://raw.githubusercontent.com/" + source, timeout=60) as response:
            payload = response.read(10 * 1024 * 1024)
        if hashlib.sha256(payload).hexdigest() != checksum:
            raise ValueError(f"Unexpected content for {path.name}")
        path.write_bytes(payload)
        print(f"Verified {path.name}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
