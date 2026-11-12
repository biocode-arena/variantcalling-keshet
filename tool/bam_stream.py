#!/usr/bin/env python3
import gzip
import shutil
import sys


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: bam_stream.py <reads.bam>", file=sys.stderr)
        return 2
    with gzip.open(sys.argv[1], "rb") as source:
        shutil.copyfileobj(source, sys.stdout.buffer, length=1 << 20)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
