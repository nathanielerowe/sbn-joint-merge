"""Shared parts of the merge: configuration, run-time state, logging, the parallel map, XML helpers.

The configuration and the run-time state below are set once, by make_overlap_friends.main(), and
read by the other modules as common.X. They are never imported by name, so no module can hold a
stale copy.
"""
import glob
import json
import os
import re
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed


# ------------------------------------------------------------------------- configuration
# Production-specific settings, from merge_config.json (see load_config).
CFG = {}                 # the whole config, also copied into the manifest
CHANNEL_CODE = {}        # channel name -> bit in ovl_gump / ovl_spine
GUMPLE_SAMPLES = None    # [(regex on the file name, sample)]
SPINE_SAMPLES = None     # [(regex on the tree name, sample)]
KEYS = None              # {"run": [candidate branch names], "subrun": [...], "event": [...]}
VERTEX = None            # [(x, y, z) candidate branch names]
TRUE_E = None            # [candidate true-energy branch names]
WEIGHT_TREES = None      # substrings that mark a friend as a weight tree
CONFIG_KEYS = ("gumple_samples", "spine_samples", "gumple_channels", "spine_channels", "key_branches",
               "vertex_branches", "true_energy_branches", "weight_trees", "spine_fakedata", "build_combined")
E_TOL = 1e-3             # true-energy agreement [GeV], only for the printed validation of the matching


# ------------------------------------------------------------------------- run-time state
T0 = time.time()
VERBOSE = 1              # -v
LOGFILE = None           # --log
JOBS = 1                 # -j: parallel ovl_tool processes
LOCK = threading.Lock()  # serialises log output
TOOL = None              # the rootio.Tool of this run


def load_config(path):
    """Read merge_config.json and set the configuration globals above."""
    global CFG, GUMPLE_SAMPLES, SPINE_SAMPLES, CHANNEL_CODE, KEYS, VERTEX, TRUE_E, WEIGHT_TREES
    try:
        CFG = json.load(open(path))
    except (OSError, ValueError) as e:
        sys.exit(f"ERROR: cannot read the config {path}: {e}")
    missing = [k for k in CONFIG_KEYS if k not in CFG]
    if missing:
        sys.exit(f"ERROR: {path} lacks {missing}")
    GUMPLE_SAMPLES = [tuple(x) for x in CFG["gumple_samples"]]
    SPINE_SAMPLES = [tuple(x) for x in CFG["spine_samples"]]
    CHANNEL_CODE = {**CFG["gumple_channels"], **CFG["spine_channels"]}
    KEYS, TRUE_E = CFG["key_branches"], CFG["true_energy_branches"]
    VERTEX = [tuple(v) for v in CFG["vertex_branches"]]
    WEIGHT_TREES = tuple(CFG["weight_trees"])


# ------------------------------------------------------------------------- logging, parallel map

def log(msg, level=1):
    """Timestamped message on stderr (and in --log), if level <= -v."""
    if level > VERBOSE:
        return
    th = threading.current_thread().name
    line = f"[{time.strftime('%H:%M:%S')} +{time.time() - T0:7.1f}s] " + ("" if th == "MainThread" else f"[{th}] ") + msg
    with LOCK:
        print(line, file=sys.stderr, flush=True)
        if LOGFILE:
            LOGFILE.write(line + "\n")
            LOGFILE.flush()


def stage(msg):
    """A stage heading in the log."""
    log(f"======== {msg} ========", 0)


def pmap(fn, items, what=""):
    """fn over items on JOBS threads (each typically runs an ovl_tool process); results in input order."""
    items = list(items)
    if JOBS <= 1 or len(items) <= 1:
        return [fn(x) for x in items]
    log(f"{what}: {len(items)} task(s) on {min(JOBS, len(items))} worker(s)", 1)
    out = [None] * len(items)
    with ThreadPoolExecutor(max_workers=min(JOBS, len(items))) as ex:
        futs = {ex.submit(fn, x): i for i, x in enumerate(items)}
        for f in as_completed(futs):
            out[futs[f]] = f.result()
    return out


# ------------------------------------------------------------------------- XML and files

def strip_comments(text):
    """The XML without its comments."""
    return re.sub(r"<!--.*?-->", "", text, flags=re.S)


def parse_mcfiles(text):
    """[{filename, tree, friends, branches: [(subchannel, additional_weight or None)]}] of an XML."""
    out = []
    for mc in re.findall(r"<MCFile\b.*?</MCFile>", strip_comments(text), re.S):
        hdr = mc.split(">", 1)[0]
        branches = []
        for b in re.findall(r"<branch\b.*?</branch>", mc, re.S):
            w = re.search(r'additional_weight\s*=\s*"([^"]*)"', b)
            branches.append((re.search(r'associated_subchannel\s*=\s*"([^"]+)"', b).group(1), w.group(1) if w else None))
        out.append(dict(filename=re.search(r'filename\s*=\s*"([^"]+)"', hdr).group(1),
                        tree=re.search(r'treename\s*=\s*"([^"]+)"', hdr).group(1),
                        friends=list(dict.fromkeys(re.findall(r'<friend treename="([^"]+)"', mc))), branches=branches))
    return out


def expand(fn):
    """The files an MCFile filename (possibly a wildcard) stands for, sorted."""
    files = sorted(glob.glob(fn)) if any(c in fn for c in "*?[") else [fn]
    if not files:
        sys.exit(f"ERROR: '{fn}' matched no files")
    return files


def base_of(xml_path):
    """The common directory of an XML's MCFile paths: the default input base."""
    return os.path.commonpath([os.path.dirname(m["filename"]) for m in parse_mcfiles(open(xml_path).read())])


def sample_of(rules, name):
    """The sample of the first (regex, sample) rule matching name, or None."""
    return next((sample for rx, sample in rules if re.search(rx, name)), None)


def weight_friends(t):
    """Weight friends of a tree, as they will be in the merged file."""
    return [f for f in t.friends if any(w in f for w in WEIGHT_TREES)]


def weight_reads(t):
    """(file, tree) of each weight friend as the merge READS it: from the inputs (reBruce trees that
    are imported later are read from their *_fakedata_slim file, given as "file::tree")."""
    out = []
    for spec in t.read_friends:
        f, tn = spec.split("::", 1) if "::" in spec else (t.files[0], spec)
        if any(w in tn for w in WEIGHT_TREES):
            out.append((f, tn))
    return out
