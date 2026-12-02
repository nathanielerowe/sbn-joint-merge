#!/usr/bin/env python3
"""check_combined_xml.py -- will PROfit find every systematic it needs? Run it before a long fit.

Applies PROfit's check (PROcreate.cxx, "Allowlist variation not in file") to every MCFile of a
combined XML: for an MCFile with at least one branch that includes systematics, every allowlisted
spline / covariance whose apply_to_subchannel (regex, unanchored search) matches one of the
MCFile's subchannels must be a branch of its main tree or of one of its friends. For a missing
shared_<knob> it also says whether the ORIGINAL knob is in that file's weight trees (if not, the
merge had nothing to copy there).

  python3 check_combined_xml.py combined_gumple_spine_v7_correlated.xml [more XMLs] [-j 16]

FileIDs are counted like PROfit's (MCFiles in XML order, from 0). No uproot needed: branch names
are read with the merge's ovl_tool (the ROOT PROfit uses), so make_overlap_friends.py and
ovl_tool.cxx must sit next to this script or in --merge-dir; root-config must be on PATH.
"""
import argparse
import glob
import os
import re
import sys
from types import SimpleNamespace

SYST_TYPES = {"spline", "covariance", "covariance_to_spline", "spline_to_covariance"}


def strip_comments(t):
    return re.sub(r"<!--.*?-->", "", t, flags=re.S)


def attr(e, a):
    m = re.search(rf'(?<![\w-]){a}\s*=\s*"([^"]*)"', e)
    return m.group(1) if m else None


def allowlist(x):
    out = []
    for e in re.findall(r"<allowlist\b[^>]*?(?:/>|>[^<]*</allowlist>)", x):
        m = re.search(r">([^<]*)</allowlist>", e)
        name = m.group(1).strip() if m and m.group(1).strip() else attr(e, "name")
        if name and attr(e, "type") in SYST_TYPES:
            out.append((name, attr(e, "type"), attr(e, "apply_to_subchannel")))
    return out


def mcfiles(x):
    out = []
    for mc in re.findall(r"<MCFile\b.*?</MCFile>", x, re.S):
        h = mc.split(">", 1)[0]
        branches = re.findall(r"<branch\b.*?</branch>", mc, re.S)
        subs = [attr(b.split(">", 1)[0], "associated_subchannel") for b in branches]
        syst = any((attr(b.split(">", 1)[0], "incl_systematics") or "true").lower() != "false" for b in branches)
        out.append(dict(file=attr(h, "filename"), tree=attr(h, "treename"), subs=subs, syst=syst,
                        friends=list(dict.fromkeys(re.findall(r'<friend treename="([^"]+)"', mc)))))
    return out


MOF = None                                   # the merge module (its Tool runs ovl_tool)


def branch_names(fn, tree):
    """Branch and leaf names of one tree in one file, or None if the file lacks the tree."""
    try:
        return MOF.TOOL.names([fn], tree, [], quiet=True)[1]
    except SystemExit:
        return None


def detector_variations(x):
    """Systematics PROfit builds from varied samples, not from weight branches: the <variation name>s
    of DetVarSections (Gumple) and the HistVarSection names (SPINE hist1d)."""
    names = set()
    for blk in re.findall(r"<DetVarFiles\b.*?</DetVarFiles>", x, re.S):
        names |= set(re.findall(r'<variation\b[^>]*?\bname\s*=\s*"([^"]+)"', blk))
    names |= set(re.findall(r'<HistVarSection\b[^>]*?\bname\s*=\s*"([^"]+)"', x))
    return names


def check(path):
    x = strip_comments(open(path).read())
    allow, mcs = allowlist(x), mcfiles(x)
    dv = detector_variations(x)
    allow = [a for a in allow if a[0] not in dv]
    print(f"{path}: {len(mcs)} MCFiles, {len(allow)} weight-based spline/covariance systematics "
          f"({len(dv)} detector variations from DetVar/HistVar sections not checked)")
    problems = 0
    for fid, mc in enumerate(mcs):
        if not mc["syst"]:
            continue
        files = sorted(glob.glob(mc["file"])) if any(c in mc["file"] for c in "*?[") else [mc["file"]]
        if not files:
            print(f"  FileID {fid}: {mc['file']} matches no file")
            problems += 1
            continue
        needed = [(n, t) for n, t, ap in allow if ap is None or any(re.search(ap, s) for s in mc["subs"])]
        trees = [mc["tree"]] + mc["friends"]
        found = MOF.pmap(lambda ft: branch_names(*ft), [(fn, t) for fn in files for t in trees], "reading branch names")
        for k, fn in enumerate(files):
            have, missing_trees, weights = set(), [], set()
            for t, b in zip(trees, found[k * len(trees):(k + 1) * len(trees)]):
                if b is None:
                    missing_trees.append(t)
                    continue
                have |= b
                if any(w in t for w in ("multisigma", "multisim", "fakedata")) and not t.endswith("_sbn"):
                    weights |= b
            missing = [(n, t) for n, t in needed if n not in have]
            if missing_trees or missing:
                problems += 1
                print(f"  FileID {fid}: {fn.split('/')[-1]} : {mc['tree']}")
                for t in missing_trees:
                    print(f"      friend tree not in the file: {t}")
                for n, t in missing:
                    why = ""
                    if n.startswith("shared_"):
                        orig = n[len("shared_"):]
                        cands = [orig, "multisigma_" + orig, "multisim_" + orig]
                        hit = [c for c in cands if c in weights]
                        why = (f"  (original {hit[0]} IS in its weight trees: the copy is missing)" if hit else
                               "  (the original knob is NOT in this file's weight trees either: nothing to copy)")
                    print(f"      missing {t:10s} {n}{why}")
    print(f"  -> {'OK: PROfit will find every required systematic' if not problems else f'{problems} MCFile file(s) with problems'}\n")
    return problems


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xmls", nargs="+")
    ap.add_argument("-j", "--jobs", type=int, default=16)
    here = os.path.dirname(os.path.abspath(__file__))
    cands = [here, os.path.join(os.path.dirname(here), "merge"), os.path.dirname(here)]
    ap.add_argument("--merge-dir", default=next((d for d in cands if os.path.exists(os.path.join(d, "make_overlap_friends.py"))), here),
                    help="directory with make_overlap_friends.py and ovl_tool.cxx (default: this script's, ../merge or .., "
                         "the first that has them)")
    ap.add_argument("--root-config", default="root-config")
    a = ap.parse_args()
    if not os.path.exists(os.path.join(a.merge_dir, "make_overlap_friends.py")):
        sys.exit(f"ERROR: make_overlap_friends.py not found in {a.merge_dir}; pass --merge-dir")
    sys.path.insert(0, a.merge_dir)
    import make_overlap_friends as MOF               # noqa: E402  (its Tool builds / finds ovl_tool)
    MOF.VERBOSE, MOF.JOBS = 0, max(1, a.jobs)
    MOF.TOOL = MOF.Tool(SimpleNamespace(root_config=a.root_config))
    sys.exit(1 if sum(check(p) for p in a.xmls) else 0)
