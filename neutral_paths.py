#!/usr/bin/env python3
"""Replace the cluster account name and the scratch path in all files of this folder by "user" and "/scratch/...".

Usage: python3 neutral_paths.py <account name> <name of the folder below /scratch>
CP2K prints both in the header and at the end of every output; nothing else is changed. Files compressed with xz are
unpacked, changed and packed again.
"""
import lzma
import os
import re
import sys


def main():
    account, scratch_folder = sys.argv[1:3]
    # CP2K breaks long paths at column 80: the rest follows on the next lines, indented and without any other text
    scratch_path = re.compile(rb"/scratch/" + re.escape(scratch_folder.encode()) + rb"\S*(?:\n(?: CP2K\|)? {20,}\S+(?=\n))*")
    changed = 0
    for folder, subfolders, files in os.walk("."):
        subfolders[:] = [name for name in subfolders if name != ".git"]
        for name in files:
            path = os.path.join(folder, name)
            with open(path, "rb") as f:
                old = f.read()
            packed = name.endswith(".xz")
            if packed:
                old = lzma.decompress(old)
            new = scratch_path.sub(b"/scratch/...", old).replace(account.encode(), b"user")
            if new != old:
                with open(path, "wb") as f:
                    f.write(lzma.compress(new) if packed else new)
                changed += 1
    print(f"{changed} files changed")


if __name__ == "__main__":
    main()
