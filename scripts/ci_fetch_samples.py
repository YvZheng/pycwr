"""Fetch pinned CINRAD volumes for CI and optional performance tests."""
import argparse
import hashlib
from pathlib import Path
import time
import urllib.request
from urllib.parse import quote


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


BENCHMARK_SAMPLES = (
    ("expertyang/read_cinrad/4d4e61ddeef2ed665db2502383b7d7cdca89b2fe/dat/"
     "Z_RADR_I_Z9411_20180806170200_O_DOR_SA_CAP.bin",
     "8641a29ac4fff4ba2cc9e68d99280cc4f6a03a360437d51073e1e86f0602d35f"),
    ("bugsuse/mradar/381c2e8ef3a7f4f2fd5c6488e62923f94f63c960/data/"
     "Z_RADR_I_Z9515_20160623063100_O_DOR_SA_CAP.bin",
     "ee09ce38fa887e24f04a091a04c7eb6806f01ff560f2b3853450a0bc42ce2127"),
    ("lihb2025/QPE_GUI/0ff3c2eec15cc9cbae50ee28238274274c5f0b1e/resources/"
     "R_RADR_I_ZA702_20230703130657_O_DOR_YLD4-D_CAP_FMT.bin.bz2",
     "4db23c7043270925caf16db6da41d458253383635c62eaaa6a84103464a2cc5c"),
)


SB_PATH = "likev/SA-SB-Radar/57ada62663cc3bca2e5fe009f90a292ce4136a14/"
# These Z9290 CB station volumes use WSR-98D framing.
XIAN_PATH = (
    "XiaoYang943/gislogic-map-services/78f7ba76e4fce89454322a54f7768a64815f2b66/"
    "isosurface/src/main/resources/data/contour/source/"
)
EXTENDED_SAMPLES = (
    (SB_PATH + "UploadFileInterval/dirtest/Z_RADR_I_Z9377_20130502075700_O_DOR_SB_CAP.bin",
     "f6a96fafb3b98d3b0eb0d5cb23867647b15de359594ac42fd2952a28288f7790"),
    (SB_PATH + "CImg-Use/Z_RADR_I_Z9398_20120717041200_O_DOR_SB_CAP.bin",
     "1c91d10da3f56a8abae24cd0e68aa20ba23b894a4cf0002e85bee51d8d34e4bb"),
    (SB_PATH + "CImg-Use/Z_RADR_I_Z9398_20120724103900_O_DOR_SB_CAP.bin",
     "0c2b2064a6625fbef4d82f90e3fd8ad67e48ee153c08d4cc13fc777b01b004f8"),
    (SB_PATH + "SA-SB-雷达基数据读取/Z_RADR_I_Z9398_20130429040700_O_DOR_SB_CAP.bin",
     "133cd88ab697e41d2b694d69e79b41fbcd1677bac37b9b9d32808982e3c81992"),
    (SB_PATH + "SA-SB-雷达基数据读取/Z_RADR_I_Z9398_20140704080600_O_DOR_SB_CAP.bin",
     "05c3d3b0a0c08c87275feaa96e73a61d6c5c9b3357141e5abbe2faac11bf350c"),
    (XIAN_PATH + "Z_RADR_I_Z9290_20230816035137_O_DOR_CB_CAP_FMT.bin.bz2",
     "4a2990c16449a8e1b23f7f5c4bcd86dabab0296b4cdd672aacc58bdd752c3393"),
    (XIAN_PATH + "Z_RADR_I_Z9290_20230816040338_O_DOR_CB_CAP_FMT.bin.bz2",
     "1b0ae4de6f55adc1668b80af41dd900e1ddfd4c201cbe2f6b492dee4f71285e6"),
)


def main(directory, benchmark=False, extended=False):
    directory.mkdir(parents=True, exist_ok=True)
    if extended:
        samples = EXTENDED_SAMPLES
    else:
        samples = SAMPLES + BENCHMARK_SAMPLES if benchmark else SAMPLES
    for source, checksum in samples:
        path = directory / Path(source).name
        owner, repo, rev, filename = source.split("/", 3)
        urls = (
            f"https://raw.githubusercontent.com/{quote(source)}",
            f"https://api.github.com/repos/{owner}/{repo}/contents/{quote(filename)}?ref={rev}",
        )
        for attempt in range(4):
            url = urls[attempt % len(urls)]
            request = urllib.request.Request(url, headers={"Accept": "application/vnd.github.raw+json"})
            try:
                with urllib.request.urlopen(request, timeout=60) as response:
                    payload = response.read(10 * 1024 * 1024)
                if hashlib.sha256(payload).hexdigest() != checksum:
                    raise ValueError(f"Unexpected content for {path.name}")
                break
            except (OSError, ValueError) as exc:
                if attempt == 3:
                    print(f"::error::Could not fetch {path.name} - {exc}")
                    raise
                time.sleep(2 ** attempt)
        path.write_bytes(payload)
        print(f"Verified {path.name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--benchmark", action="store_true", help="also fetch three extra volumes")
    mode.add_argument("--extended", action="store_true", help="fetch only five legacy SB and two Xi'an WSR-98D volumes")
    args = parser.parse_args()
    main(args.directory, args.benchmark, args.extended)
