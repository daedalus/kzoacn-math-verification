#!/usr/bin/env python3
"""Decompress a .tar.zst archive to a target directory."""
import sys, tarfile
import zstandard as zstd

src, out = sys.argv[1], sys.argv[2]
dctx = zstd.ZstdDecompressor()
with open(src, 'rb') as fh:
    with dctx.stream_reader(fh) as r:
        with tarfile.open(fileobj=r, mode='r|') as tf:
            tf.extractall(out)
print("extracted", src, "->", out)
