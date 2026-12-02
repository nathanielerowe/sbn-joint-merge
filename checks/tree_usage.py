#!/usr/bin/env python3
"""tree_usage.py -- how much of the files make_overlap_friends.py copies is actually used?

PROfit reads, from each MCFile's file, only the main tree and its <friend> trees. Everything else
in those files is copied by the merge but never read. This lists, per file and in total, the
compressed size of the used trees, of the unused ones, and of whatever is not a tree.

  python3 tree_usage.py GumpleANLOct21.xml spine_icarus_combined.xml [--top 10]

SPINE's reBruce trees in the *_fakedata_slim files are imported by the merge, so a <tree>_fakedataTree
counts as used. Needs uproot (no ROOT).
"""
import argparse
import glob
import os
import re
from collections import defaultdict

import uproot


def mcfiles(xml):
    t = re.sub(r"<!--.*?-->", "", open(xml).read(), flags=re.S)
    out = []
    for mc in re.findall(r"<MCFile\b.*?</MCFile>", t, re.S):
        hdr = mc.split(">", 1)[0]
        fn = re.search(r'filename\s*=\s*"([^"]+)"', hdr).group(1)
        tree = re.search(r'treename\s*=\s*"([^"]+)"', hdr).group(1)
        friends = re.findall(r'<friend treename="([^"]+)"', mc)
        out.append((fn, tree, friends))
    return out


def trees_in(f):
    """{path: compressed bytes} of every TTree in the file (recursing into directories)."""
    res = {}
    for key, cls in f.classnames(recursive=True, cycle=False).items():
        if cls == "TTree":
            try:
                res[key] = f[key].compressed_bytes
            except Exception:
                res[key] = 0
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xmls", nargs="+")
    ap.add_argument("--top", type=int, default=10, help="largest unused trees to list")
    a = ap.parse_args()

    used = defaultdict(set)                                   # file -> trees PROfit reads
    for xml in a.xmls:
        for pattern, tree, friends in mcfiles(xml):
            for fn in sorted(glob.glob(pattern)) if any(c in pattern for c in "*?[") else [pattern]:
                used[fn] |= {tree, *friends, tree + "_fakedataTree"}

    tot = {"file": 0, "used": 0, "unused": 0}
    unused_all = []
    print(f"{'file':60s} {'size':>9s} {'used':>9s} {'unused':>9s} {'other':>8s}")
    for fn in sorted(used):
        size = os.path.getsize(fn)
        with uproot.open(fn) as f:
            tr = trees_in(f)
        u = sum(b for k, b in tr.items() if k in used[fn])
        n = sum(b for k, b in tr.items() if k not in used[fn])
        unused_all += [(b, fn, k) for k, b in tr.items() if k not in used[fn]]
        missing = sorted(t for t in used[fn] if t not in tr and not t.endswith("_fakedataTree"))
        tot["file"] += size; tot["used"] += u; tot["unused"] += n
        print(f"{os.path.basename(fn)[:60]:60s} {size / 1e9:8.2f}G {u / 1e9:8.2f}G {n / 1e9:8.2f}G {(size - u - n) / 1e9:7.2f}G"
              + (f"   (not found: {missing})" if missing else ""))
    other = tot["file"] - tot["used"] - tot["unused"]
    print(f"\n{len(used)} files, {tot['file'] / 1e9:.1f} GB copied by the merge:")
    print(f"  used trees   {tot['used'] / 1e9:8.1f} GB  ({100 * tot['used'] / max(tot['file'], 1):.0f}%)")
    print(f"  unused trees {tot['unused'] / 1e9:8.1f} GB  ({100 * tot['unused'] / max(tot['file'], 1):.0f}%)")
    print(f"  not in trees {other / 1e9:8.1f} GB  (headers, other objects, free space)")
    if unused_all:
        print("\nlargest unused trees:")
        for b, fn, k in sorted(unused_all, reverse=True)[:a.top]:
            print(f"  {b / 1e9:7.2f} GB  {os.path.basename(fn)} : {k}")


if __name__ == "__main__":
    main()
