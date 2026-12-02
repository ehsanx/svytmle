"""Write a distributable R source archive with neutral tar owner metadata."""
import argparse
import copy
import gzip
import tarfile
from pathlib import Path


def normalize(source, target):
    with tarfile.open(source, "r:gz") as original, target.open("xb") as output:
        with gzip.GzipFile(filename="", mode="wb", fileobj=output, mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode="w") as archive:
                for entry in original:
                    member = copy.copy(entry)
                    member.uid = member.gid = 0
                    member.uname = member.gname = "builder"
                    member.pax_headers = {
                        k: v for k, v in entry.pax_headers.items()
                        if k not in {"uid", "gid", "uname", "gname"}
                    }
                    archive.addfile(member, original.extractfile(entry) if entry.isfile() else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target", type=Path, help="new path for the normalized archive")
    args = parser.parse_args()
    normalize(args.source, args.target)
