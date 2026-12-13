"""Case 08-matched-port: unpacks the one input over 5 MB. Python 3 standard library only.

    python make_inputs.py <workdir>

writes <workdir>/h2/A/S-4.dat and <workdir>/h2/B/S-4.dat, the tetrahedra of the fine mesh (186 624 elements, 5.66 MB, the same
in both runs), from the gzip file h2/S-4.dat.gz beside this script, which holds them byte for byte (sha256 of the unpacked
file in case.json). Every other input of the case is frozen in h1/ and h2/ (each under 5 MB). The gzip file was made
with `gzip -9 -n` from the file written by the script that made the case's inputs
(not included).
"""
import gzip
import pathlib
import shutil
import sys

HERE = pathlib.Path(__file__).resolve().parent


def main(workdir):
    workdir = pathlib.Path(workdir)
    for run in ("A", "B"):
        out = workdir / "h2" / run / "S-4.dat"
        out.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(HERE / "h2" / "S-4.dat.gz", "rb") as fi, open(out, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        print(f"wrote {out}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
