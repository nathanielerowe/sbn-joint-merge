#!/usr/bin/env python3
"""make_overlap_friends.py -- prepare Gumple + SPINE files for the combined PROfit fit.

Every MCFile input file is copied to <out-base>/<path relative to the input base>; new friend trees
are written into the copies, the originals are never touched. PROfit only reads friends from the
main tree's own file, hence the copies.

  1. Same interaction? In each trigger (run, event), Gumple and SPINE selected entries are paired by
     reconstructed-vertex distance (nearest first, one-to-one, <= --vtx-tol cm).
  2. Same systematic? For every knob both XMLs use, matched events must carry the same weights on
     the common knob points (splines) or universes (covariances). Then the knob is SHARED: both
     analyses read it as shared_<knob>, restricted to the common points/universes. Otherwise it is
     SPLIT: each reads its own (Gumple's renamed gumple_<knob> where the names clash).
  3. Write, in ONE pass per merged file:
         <tree>_ovl            every MCFile tree, 3 Int_t branches:
                                 ovl_id     interaction id (shared by a matched pair, unique otherwise)
                                 ovl_gump   Gumple channel bits (1 numu1p, 2 numuMP; 0 = not selected)
                                 ovl_spine  SPINE channel bits (1 ccqelike, 2 nproton; 0 = not selected)
         <tree>_fakedataTree   SPINE only: reBruce dials imported from the *_fakedata_slim files;
                               no-op dials (weight 1) for samples without reBruce output (dirt)
         <weight tree>_sbn     the shared_<knob> (and gumple_<knob>) copies, only in weight trees
                               that hold at least one of them
  4. merge_manifest.json records it all (and this run's config) for build_combined.py.

Production-specific settings (sample names, channel bits, branch names, file patterns, and what
build_combined.py needs) are in merge_config.json next to this script, or --config.

Typical use:
  python3 make_overlap_friends.py --gumple G.xml --spine S.xml --gumple-out-base OUT/g --spine-out-base OUT/s -j 48
Needs numpy and the C++ ROOT that PROfit uses (root-config on PATH); ovl_tool.cxx must sit next to
this script and is compiled on first use (the compiler is root-config --cxx, or $CXX).
"""
import argparse, glob, hashlib, json, os, re, shlex, shutil, stat, subprocess, sys, tempfile, threading, time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

# ------------------------------------------------------------------------- configuration
# Production-specific settings live in merge_config.json (next to this script, or --config).
CFG, CHANNEL_CODE = {}, {}
GUMPLE_SAMPLES = SPINE_SAMPLES = KEYS = VERTEX = TRUE_E = WEIGHT_TREES = None
E_TOL = 1e-3          # true-energy agreement [GeV]; only used by the printed validation of the matching
CONFIG_KEYS = ("gumple_samples", "spine_samples", "gumple_channels", "spine_channels", "key_branches",
               "vertex_branches", "true_energy_branches", "weight_trees", "spine_fakedata", "build_combined")


def load_config(path):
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

# ------------------------------------------------------------------------- logging
T0, VERBOSE, LOGFILE, JOBS, LOCK = time.time(), 1, None, 1, threading.Lock()


def log(msg, level=1):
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
    log(f"======== {msg} ========", 0)


def pmap(fn, items, what=""):
    """fn over items on JOBS threads (each runs ovl_tool subprocesses); results in input order."""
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

# ------------------------------------------------------------------------- XML


def strip_comments(t):
    return re.sub(r"<!--.*?-->", "", t, flags=re.S)


def parse_mcfiles(text):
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


def common_systematics(gtext, stext, spine_extra=()):
    """[{spine, gumple_branch, kind, in_spine_xml}] for every weight knob both XMLs use (Gumple may
    prefix multisigma_/multisim_), plus Gumple knobs whose branch exists in SPINE's fake-data trees
    (spine_extra) even though spine.xml does not list them (build_combined.py then adds the entry)."""
    def elements(text, tag):
        res = {}
        for e in re.findall(rf"<{tag}\b[^>]*?(?:/>|>[^<]*</{tag}>)", strip_comments(text)):
            t, m = re.search(rf">([^<]*)</{tag}>", e), re.search(r'(?<![\w-])name="([^"]+)"', e)
            name = t.group(1).strip() if t and t.group(1).strip() else (m.group(1) if m else None)
            if name:
                res[name] = re.search(r'type="([^"]+)"', e).group(1)
        return res
    g, s = elements(gtext, "systematic"), elements(stext, "allowlist")
    out = []
    for gn, gt in g.items():
        sn = gn if gn in s else next((gn[len(p):] for p in ("multisigma_", "multisim_") if gn.startswith(p) and gn[len(p):] in s), None)
        if sn and "mcstat" not in (gt, s[sn]):
            out.append(dict(spine=sn, gumple_branch=gn, kind="covariance" if "covariance" in gt + s[sn] else "spline",
                            in_spine_xml=True))
        elif gn in spine_extra and gt == "spline":
            out.append(dict(spine=gn, gumple_branch=gn, kind="spline", in_spine_xml=False))
    return out


def expand(fn):
    files = sorted(glob.glob(fn)) if any(c in fn for c in "*?[") else [fn]
    if not files:
        sys.exit(f"ERROR: '{fn}' matched no files")
    return files


def base_of(xml_path):
    return os.path.commonpath([os.path.dirname(m["filename"]) for m in parse_mcfiles(open(xml_path).read())])


def sample_of(rules, s):
    return next((name for rx, name in rules if re.search(rx, s)), None)

# ------------------------------------------------------------------------- compiled ROOT helper


class Tool:
    """ovl_tool: all ROOT I/O. Built once from ovl_tool.cxx with the compiler ROOT was built with."""
    def __init__(self, a):
        self.tmp, self.n, self.lock = tempfile.mkdtemp(prefix="ovl_tool_"), 0, threading.Lock()
        self.exe = self.build(a)

    @staticmethod
    def runnable(exe):
        try:
            subprocess.run([exe], capture_output=True, timeout=60)
            return True
        except OSError:
            return False

    def build(self, a):
        here = os.path.dirname(os.path.abspath(__file__))
        src, rc = os.path.join(here, "ovl_tool.cxx"), shutil.which(a.root_config) or a.root_config
        if not os.path.exists(src):
            sys.exit(f"ERROR: {src} not found: it must sit next to this script")
        if not os.path.exists(rc):
            sys.exit(f"ERROR: '{a.root_config}' not found: set up the ROOT PROfit uses, or pass --root-config")
        q = lambda *x: subprocess.run([rc, *x], capture_output=True, text=True).stdout
        ver = q("--version").strip()
        tag = hashlib.sha1((open(src).read() + ver + rc + os.environ.get("CXX", "")).encode()).hexdigest()[:10]
        dirs = [here, os.path.expanduser("~/.cache/ovl_tool")]
        for d in dirs:
            exe = os.path.join(d, f"ovl_tool_{tag}")
            if os.path.exists(exe) and self.runnable(exe):
                return exe
        # ROOT's own compiler: another one links a different libstdc++ (GLIBCXX/CXXABI errors)
        cxx = next((shutil.which(c) for c in (q("--cxx").strip(), os.environ.get("CXX"), "g++") if c and shutil.which(c)), None)
        if not cxx:
            sys.exit("ERROR: no C++ compiler found; set CXX to the g++ that built ROOT")
        so = subprocess.run([cxx, "-print-file-name=libstdc++.so"], capture_output=True, text=True).stdout.strip()
        rpath = [f"-Wl,-rpath,{os.path.dirname(os.path.realpath(so))}"] if os.path.isabs(so) else []
        for d in dirs:
            try:
                os.makedirs(d, exist_ok=True)
            except OSError:
                continue
            exe = os.path.join(d, f"ovl_tool_{tag}")
            cmd = [cxx, "-O2", "-o", exe, src] + q("--cflags").split() + q("--libs").split() + rpath
            log(f"building ovl_tool (ROOT {ver}): {' '.join(shlex.quote(c) for c in cmd)}", 0)
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode:
                sys.exit("ERROR: building ovl_tool failed:\n" + r.stderr +
                         ("\nHINT: set CXX to the g++ that built ROOT" if "GLIBCXX" in r.stderr or "CXXABI" in r.stderr else ""))
            if self.runnable(exe):
                return exe
        sys.exit(f"ERROR: could not build a runnable ovl_tool in {' or '.join(dirs)} (no exec permission?)")

    def run_many(self, reqs, quiet=False):
        """Several (cmd, kv) requests in ONE ovl_tool process (run in order; ROOT starts once).
        Returns the output path of each request and the process' stdout."""
        files, outs = [], []
        for cmd, kv in reqs:
            with self.lock:
                self.n += 1
                idx = self.n
            req = os.path.join(self.tmp, f"req{idx:05d}_{cmd}.txt")
            out = os.path.join(self.tmp, f"out{idx:05d}")
            with open(req, "w") as f:
                f.write(f"CMD\t{cmd}\nVERBOSE\t{max(0, VERBOSE - 1)}\nOUT\t{out}\n")
                for k, v in kv:
                    f.write(f"{k}\t{str(v).replace(chr(10), ' ').replace(chr(9), ' ')}\n")
            files.append(req)
            outs.append(out)
        p = subprocess.run([self.exe] + files, capture_output=True, text=True)
        for line in p.stderr.splitlines():                 # quiet: a failure is an expected answer (probes)
            log(line, 0 if line.startswith("ERROR") and not quiet else 2)
        if p.returncode:
            cmds = ",".join(c for c, _ in reqs)
            raise SystemExit(f"ERROR: ovl_tool {cmds} failed (exit {p.returncode}); rerun: {self.exe} {' '.join(files)}\n{p.stderr}")
        return outs, p.stdout

    def run(self, cmd, kv, quiet=False):
        outs, stdout = self.run_many([(cmd, kv)], quiet)
        return outs[0], stdout

    def names(self, files, tree, friends, quiet=False):
        out, _ = self.run("names", [("TREE", tree)] + [("FILE", f) for f in files] + [("FRIEND", x) for x in friends], quiet)
        n, names = 0, set()
        for line in open(out):
            k, _, v = line.rstrip("\n").partition("\t")
            n = int(v) if k == "N" else n
            if k == "NAME":
                names.add(v)
        return n, names

    def eval(self, file, tree, friends, exprs):
        out, _ = self.run("eval", [("TREE", tree), ("FILE", file)] + [("FRIEND", x) for x in friends] + [("EXPR", e) for e in exprs])
        a = np.fromfile(out, dtype="<f8")
        return a.reshape(len(exprs), a.size // len(exprs))

    def write_req(self, file, tree, cols):
        d, base = tree.rsplit("/", 1) if "/" in tree else ("", tree)
        inp = os.path.join(self.tmp, f"cols{threading.get_ident()}_{abs(hash(file + tree))}.bin")
        with open(inp, "wb") as f:
            for v in cols.values():
                np.asarray(v, dtype="<i4").tofile(f)
        return ("write", [("FILE", file), ("DIR", d), ("NAME", base + "_ovl"), ("TITLE", f"selection flags for {tree}"),
                          ("N", len(next(iter(cols.values())))), ("IN", inp), ("VECTOR", 0), ("FORCE", 1)] +
                [("BR", b) for b in cols])

    def write_many(self, file, items):
        """<tree>_ovl for every (tree, cols) of one file, in one process."""
        self.run_many([self.write_req(file, tree, cols) for tree, cols in items])

    def nuniv(self, file, trees, branches):
        out, _ = self.run("nuniv", [("FILE", file)] + [("TREES", t) for t in trees] + [("BRANCH", b) for b in branches])
        return {b: int(n) for k, b, n, *_ in (l.rstrip("\n").split("\t") for l in open(out)) if k == "U"}

    def vecs_multi(self, files, tree, friends, branches, entries):
        """{branch: None (not on this chain) or [vector at each entry]}: one pass, one process."""
        out, _ = self.run("vecsmulti", [("TREE", tree)] + [("FILE", f) for f in files] + [("FRIEND", x) for x in friends] +
                          [("BRANCH", b) for b in branches] + [("ENTRY", int(e)) for e in entries])
        buf, pos, res = open(out, "rb").read(), 0, {}
        for b in branches:
            ok = int(np.frombuffer(buf, "<i4", 1, pos)[0])
            pos += 4
            if not ok:
                res[b] = None
                continue
            vals = []
            for _ in entries:
                n = int(np.frombuffer(buf, "<i4", 1, pos)[0])
                vals.append(np.frombuffer(buf, "<f8", n, pos + 4).copy())
                pos += 4 + 8 * n
            res[b] = vals
        return res

    @staticmethod
    def import_req(file, src, srctree, outtree, maintree):
        """Copy SRCTREE of SRC into FILE as OUTTREE (entry count checked against MAINTREE)."""
        return ("import", [("FILE", file), ("SRC", src), ("SRCTREE", srctree), ("OUTTREE", outtree), ("MAINTREE", maintree)])

    @staticmethod
    def unit_req(file, tree, outtree, dials):
        """OUTTREE next to TREE with every dial at weight 1 on knob values [0, 1]."""
        return ("unitdials", [("FILE", file), ("TREE", tree), ("OUTTREE", outtree)] + [("BR", d) for d in dials])

    def cvcheck(self, files, tree, friends, branches):
        """{branch: None (not on this chain) or (entries with knob 0, of which |w(0) - 1| > 1e-6,
        largest |w(0) - 1|, entries without knob 0)} over every entry."""
        out, _ = self.run("cvcheck", [("TREE", tree)] + [("FILE", f) for f in files] + [("FRIEND", x) for x in friends] +
                          [("BRANCH", b) for b in branches])
        res = {}
        for line in open(out):
            _, b, st, w0, bad, dev, wo = line.rstrip("\n").split("\t")
            res[b] = None if st != "ok" else (int(w0), int(bad), float(dev), int(wo))
        return res

    def copy_req(self, file, tree, items):
        """<tree>_sbn with (old, new, universe indices, knob values or None) copies, or a placeholder.
        Copies whose old branch the tree lacks are skipped by ovl_tool (SKIPMISSING), so no `names`
        probe is needed; whole-vector copies are basket copies."""
        return ("trunc", [("FILE", file), ("TREE", tree), ("OUTTREE", tree + "_sbn"), ("FORCE", 1), ("SKIPMISSING", 1)] +
                [("OLD", o) for o, _, _, _ in items] + [("NEW", n) for _, n, _, _ in items] +
                [("IDX", ",".join(map(str, ix))) for _, _, ix, _ in items] +
                [("SIGMA", "-" if sg is None else ",".join(repr(float(x)) for x in sg)) for *_, sg in items])


TOOL = None

# ------------------------------------------------------------------------- merged copies


class Copies:
    """src -> <out-base>/<relative path>. All destinations are checked before any work; copies then
    run in the background, and dest() waits only for the file it is asked for.
    Files are copied in chunks (--copy-chunk-mb) that the JOBS workers copy concurrently, largest
    file first: one multi-GB file no longer limits the wall time to one stream's bandwidth (which on
    a parallel file system is a small fraction of the total). Each chunk is an in-kernel
    copy_file_range, or pread/pwrite where that is not available."""
    def __init__(self, a):
        self.bases = {"gumple": (a.gumple_in_base, a.gumple_out_base), "spine": (a.spine_in_base, a.spine_out_base)}
        self.a, self.done, self.pool = a, {}, None
        self.chunk = max(1, int(a.copy_chunk_mb)) << 20
        self.parts, self.final, self.locks, self.dpath = {}, {}, {}, {}

    def path(self, src, side):
        ib, ob = self.bases[side]
        if not src.startswith(ib + "/"):
            sys.exit(f"ERROR: {src} is not under --{side}-in-base {ib}")
        return ob + src[len(ib):]

    def start(self, needed):
        plan = list(dict.fromkeys((s, self.path(s, side)) for s, side in needed))
        todo = [(s, d) for s, d in plan if not self._reuse(s, d)]
        log(f"{len(plan)} file(s): {len(todo)} to copy ({sum(os.path.getsize(s) for s, _ in todo) / 1e9:.1f} GB), "
            f"{len(plan) - len(todo)} reused (--resume)", 0)
        for s, d in plan:
            if os.path.exists(d) and not (self.a.resume or self.a.force):
                sys.exit(f"ERROR: {d} exists; --force re-creates it from the original, --resume reuses it")
            os.makedirs(os.path.dirname(d), exist_ok=True)
        nj = max(1, self.a.copy_jobs)
        self.pool = ThreadPoolExecutor(max_workers=nj, thread_name_prefix="copy")
        self.t0, self.bytes = time.time(), sum(os.path.getsize(s) for s, d in plan if not self._reuse(s, d))
        self.copied, self.clock = 0, threading.Lock()
        if self.bytes:
            log(f"copying {self.bytes / 1e9:.1f} GB on {nj} stream(s) (--copy-jobs), {self.chunk >> 20} MB chunks", 0)
            threading.Thread(target=self._progress, daemon=True).start()
        for s, d in sorted(plan, key=lambda x: -os.path.getsize(x[0])):
            self.locks[s], self.dpath[s] = threading.Lock(), d
            if self._reuse(s, d):
                self.final[s] = d
                self.parts[s] = []
                continue
            size = os.path.getsize(s)
            with open(d + ".partial", "wb") as fo:          # the destination at its final size
                fo.truncate(size)
            self.parts[s] = [self.pool.submit(self._count, s, d + ".partial", off, min(self.chunk, size - off))
                             for off in range(0, size, self.chunk)] or [self.pool.submit(lambda: None)]

    def _count(self, s, partial, off, n):
        t = self._chunk(s, partial, off, n)
        with self.clock:
            self.copied += n
        return t

    def _progress(self):
        """Copy rate every minute, so a slow file system is visible instead of a silent wait."""
        while True:
            time.sleep(60)
            with self.clock:
                c = self.copied
            if c >= self.bytes:
                return
            dt = time.time() - self.t0
            rate = c / max(dt, 1e-9)
            eta = (self.bytes - c) / rate if rate > 0 else float("inf")
            log(f"copies: {c / 1e9:.1f} of {self.bytes / 1e9:.1f} GB after {dt / 60:.0f} min ({rate / 1e9:.2f} GB/s"
                + (f", ~{eta / 60:.0f} min left)" if eta != float("inf") else ")"), 0)

    def _reuse(self, s, d):
        return self.a.resume and not self.a.force and os.path.exists(d) and os.path.getsize(d) >= os.path.getsize(s)

    @staticmethod
    def _chunk(s, partial, off, n):
        fi, fo = os.open(s, os.O_RDONLY), os.open(partial, os.O_WRONLY)
        try:
            done = 0
            use_cfr = hasattr(os, "copy_file_range")
            while done < n:
                if use_cfr:
                    try:
                        k = os.copy_file_range(fi, fo, n - done, off + done, off + done)
                    except OSError:                       # e.g. not supported across these file systems
                        use_cfr = False
                        continue
                else:
                    buf = os.pread(fi, min(n - done, 64 << 20), off + done)
                    k = os.pwrite(fo, buf, off + done) if buf else 0
                if k <= 0:
                    raise OSError(f"copy of {s} stalled at byte {off + done}")
                done += k
        finally:
            os.close(fi)
            os.close(fo)
        return time.time()

    def dest(self, src):
        with self.locks[src]:
            if src not in self.final:
                for f in self.parts[src]:
                    f.result()                              # re-raises a failed chunk
                d = self.dpath[src]
                p = d + ".partial"
                if os.path.getsize(p) != os.path.getsize(src):
                    raise SystemExit(f"ERROR: copy of {src} has {os.path.getsize(p)} bytes, expected {os.path.getsize(src)}")
                shutil.copystat(src, p)
                os.chmod(p, os.stat(p).st_mode | stat.S_IWUSR)
                os.replace(p, d)
                log(f"copied {os.path.basename(d)}", 1)
                self.final[src] = d
            self.done[src] = self.final[src]
            return self.final[src]

    def finish(self):
        for s in self.parts:
            self.dest(s)
        self.pool.shutdown()
        ends = [f.result() for fs in self.parts.values() for f in fs if f.result() is not None]
        if self.bytes and ends:
            dt = max(ends) - self.t0
            log(f"copies: {self.bytes / 1e9:.1f} GB in {dt:.0f} s ({self.bytes / 1e9 / max(dt, 1e-9):.2f} GB/s)", 0)


# ------------------------------------------------------------------------- trees


class Tree:
    """One MCFile's chain (files, main tree, friends) and its branch/leaf names."""
    def __init__(self, mc, side):
        self.mc, self.side, self.files = mc, side, expand(mc["filename"])
        self.tree, self.friends = mc["tree"], list(mc["friends"])   # friends in the MERGED file (what PROfit reads)
        self.read_friends = list(self.friends)   # what the merge itself reads: "tree", or "file::tree" elsewhere
        self.import_ = None                      # (slim file, tree): reBruce tree to import into the copy
        self.unit_dials = None                   # dials of a no-op fake-data tree to write into the copy
        self.n, self.names = TOOL.names(self.files, self.tree, self.friends)
        self.sample = sample_of(GUMPLE_SAMPLES if side == "gumple" else SPINE_SAMPLES,
                                os.path.basename(self.files[0]) if side == "gumple" else self.tree)
        if not self.sample:
            sys.exit(f"ERROR: no sample rule for {side} {self.files[0]} : {self.tree}")

    def find(self, cands, override, what):
        if override:
            return override.split(",") if isinstance(cands[0], tuple) else override
        hit = next((c for c in cands if all(x in self.names for x in (c if isinstance(c, tuple) else (c,)))), None)
        if hit is None and what:
            alike = sorted(n for n in self.names if any(k in n.lower() for k in what.split("|")))[:15]
            sys.exit(f"ERROR: no {what} branches in {self.side} {self.tree}; pass the override option. Look-alikes: {alike}")
        return list(hit) if isinstance(hit, tuple) else hit


def evaluate(trees, exprs_of):
    """Evaluate expressions per entry (like PROfit: GetNdata + EvalInstance(0)), one ovl_tool job
    per file, all files in parallel. Returns per tree {expr: array} and its per-file sizes."""
    tasks = [(ti, f) for ti, t in enumerate(trees) for f in t.files if t.n]
    res = pmap(lambda x: TOOL.eval(x[1], trees[x[0]].tree, trees[x[0]].friends, exprs_of[x[0]]), tasks, "evaluating")
    out = []
    for ti, t in enumerate(trees):
        parts = [r for (tj, _), r in zip(tasks, res) if tj == ti]
        full = np.concatenate(parts, axis=1) if parts else np.zeros((len(exprs_of[ti]), 0))
        t.sizes = [p.shape[1] for p in parts] or [0] * len(t.files)
        out.append(dict(zip(exprs_of[ti], full)))
    return out

# ------------------------------------------------------------------------- 1. interaction matching


def load(mcs, side, a):
    trees = pmap(lambda mc: Tree(mc, side), mcs, f"opening {side} trees")
    sub = a.match_on == "run,subrun,event"
    exprs = []
    for t in trees:
        t.keys = [t.find(KEYS[k], getattr(a, f"{side}_keys", None) and getattr(a, f"{side}_keys").split(",")[i], k)
                  for i, k in enumerate(("run", "subrun", "event")) if k != "subrun" or sub]
        t.vtx = t.find(VERTEX, getattr(a, f"{side}_vtx"), "vtx|vertex")
        t.true_e = t.find(TRUE_E, None, None)
        exprs.append(t.keys + t.vtx + ([t.true_e] if t.true_e else []) + [w for _, w in t.mc["branches"] if w])
    for t, v in zip(trees, evaluate(trees, exprs)):
        n = t.n
        t.key = np.stack([v[k] for k in t.keys], axis=1).astype(np.int64) if n else np.zeros((0, len(t.keys)), np.int64)
        t.xyz = np.stack([v[x] for x in t.vtx], axis=1) if n else np.zeros((0, 3))
        e = v[t.true_e] if t.true_e and n else np.full(n, np.nan)
        t.e = np.where(np.isfinite(e) & (e > 0), e, np.nan)
        t.own = np.zeros(n, dtype=np.int32)
        for sc, w in t.mc["branches"]:
            sel = np.ones(n, bool) if not w else (np.nan_to_num(v[w]) != 0)
            t.own[sel] |= CHANNEL_CODE[sc.split("_")[2]]
        log(f"[{side} {t.sample}] {os.path.basename(t.files[0])} {t.tree}: {n} entries, {(t.own > 0).sum()} selected", 1)
    return trees


def _norm(dd):
    """|dvtx| exactly as np.linalg.norm of one 3-vector (the original per-pair code): the vectorised
    sum of squares can differ in the last bit, which would reorder exactly tied candidates."""
    return np.array([np.linalg.norm(v) for v in dd]) if len(dd) else np.zeros(0)


def _pairs_within(xg, xs, tol, block=4_000_000):
    """(d, gi, si) of every G x S pair with |dvtx| <= tol, in blocks so a large group never builds
    the full distance matrix. Prefilter vectorised, exact distance for the few candidates."""
    rows = max(1, block // max(1, len(xs)))
    out = []
    for g0 in range(0, len(xg), rows):
        dd = xg[g0:g0 + rows, None, :] - xs[None, :, :]
        gi, si = np.nonzero(np.einsum("ijk,ijk->ij", dd, dd) <= (tol * (1 + 1e-9)) ** 2)
        d = _norm(dd[gi, si])
        ok = d <= tol
        out.append((d[ok], gi[ok] + g0, si[ok]))
    if not out:
        return np.zeros(0), np.zeros(0, np.int64), np.zeros(0, np.int64)
    return tuple(np.concatenate(x) for x in zip(*out))


def _count_close_e(eg, es, tol, block=4_000_000):
    rows = max(1, block // max(1, len(es)))
    return int(sum(np.count_nonzero(np.abs(eg[g0:g0 + rows, None] - es[None, :]) <= tol) for g0 in range(0, len(eg), rows)))


def match(gtrees, strees, a):
    """Pair selected entries of the same trigger by vertex distance; set ovl_id / partner per entry.
    Same result as pairing nearest-first per trigger (ties by Gumple, then SPINE order), vectorised:
    1-vs-1 triggers (almost all) in one numpy pass, larger ones per trigger on small matrices."""
    trees = gtrees + strees
    for t in trees:
        t.partner, t.ovl_id = np.zeros(t.n, np.int32), np.full(t.n, -1, np.int64)
    samples = list(dict.fromkeys(t.sample for t in trees))
    tid, ent, side, smp, key, xyz, en = [], [], [], [], [], [], []
    for ti, t in enumerate(trees):                            # selected entries, in the order the triggers are met
        i = np.nonzero(t.own > 0)[0]
        tid.append(np.full(len(i), ti)); ent.append(i); side.append(np.full(len(i), t.side == "spine"))
        smp.append(np.full(len(i), samples.index(t.sample))); key.append(t.key[i]); xyz.append(t.xyz[i]); en.append(t.e[i])
    tid, ent, side, smp = (np.concatenate(x) for x in (tid, ent, side, smp))
    key, xyz, en = np.concatenate(key).astype(np.int64), np.concatenate(xyz).astype(float), np.concatenate(en).astype(float)
    stats, dist, nid = defaultdict(Counter), defaultdict(list), 1
    accepted = []                                             # (trigger rank, order within trigger, gumple row, spine row, d)
    if len(tid):
        _, first, inv = np.unique(np.column_stack([smp, key]), axis=0, return_index=True, return_inverse=True)
        rank = np.empty(len(first), np.int64)
        rank[np.argsort(first, kind="stable")] = np.arange(len(first))
        grp = rank[inv.reshape(-1)]                           # trigger number, in order of first appearance
        order = np.lexsort((side, grp))                       # by trigger, Gumple rows first, original order kept
        grp_s = grp[order]
        ng_all = np.bincount(grp, weights=~side, minlength=len(first)).astype(np.int64)
        ns_all = np.bincount(grp, weights=side, minlength=len(first)).astype(np.int64)
        start = np.searchsorted(grp_s, np.arange(len(first)))
        gsmp = smp[order][start]                              # sample of each trigger
        for k, name in enumerate(samples):
            m = gsmp == k
            if m.any():
                stats[name]["gumple selected"] += int(ng_all[m].sum())
                stats[name]["spine selected"] += int(ns_all[m].sum())
        g_used, s_used = np.zeros(len(tid), bool), np.zeros(len(tid), bool)
        one = np.nonzero((ng_all == 1) & (ns_all == 1))[0]    # 1 Gumple vs 1 SPINE entry: the common case
        if len(one):
            r_g, r_s = order[start[one]], order[start[one] + 1]
            dd = xyz[r_g] - xyz[r_s]
            d = np.sqrt(np.einsum("ij,ij->i", dd, dd))
            edge = np.nonzero(np.abs(d - a.vtx_tol) <= 1e-9 * max(1.0, a.vtx_tol))[0]
            d[edge] = _norm(dd[edge])                         # decide the boundary exactly as before
            ok = d <= a.vtx_tol
            g_used[r_g[ok]] = s_used[r_s[ok]] = True
            accepted += zip(one[ok], np.zeros(ok.sum(), int), r_g[ok], r_s[ok], d[ok])
        many = np.nonzero((ng_all > 0) & (ns_all > 0) & ~((ng_all == 1) & (ns_all == 1)))[0]
        for g in many:                                        # several entries on a side: greedy per trigger
            rows = order[start[g]:start[g] + ng_all[g] + ns_all[g]]
            G, S = rows[:ng_all[g]], rows[ng_all[g]:]
            d, gi, si = _pairs_within(xyz[G], xyz[S], a.vtx_tol)
            ug, us, w = set(), set(), 0
            for c in np.lexsort((si, gi, d)):
                if gi[c] in ug or si[c] in us:
                    continue
                ug.add(gi[c]), us.add(si[c])
                g_used[G[gi[c]]] = s_used[S[si[c]]] = True
                accepted.append((g, w, G[gi[c]], S[si[c]], d[c]))
                w += 1
        accepted.sort(key=lambda x: (x[0], x[1]))
        # validation: same true energy but not paired by the vertex (unpaired rows of the same trigger)
        if len(one):
            r_g, r_s = order[start[one]], order[start[one] + 1]
            free = ~g_used[r_g] & ~s_used[r_s] & (np.abs(en[r_g] - en[r_s]) <= E_TOL)
            for k, name in enumerate(samples):
                c = int(np.count_nonzero(free & (smp[r_g] == k)))
                if c:
                    stats[name]["truth says same, vertex did not"] += c
        for g in many:
            rows = order[start[g]:start[g] + ng_all[g] + ns_all[g]]
            G, S = rows[:ng_all[g]], rows[ng_all[g]:]
            G, S = G[~g_used[G]], S[~s_used[S]]
            c = _count_close_e(en[G], en[S], E_TOL) if len(G) and len(S) else 0
            if c:
                stats[samples[gsmp[g]]]["truth says same, vertex did not"] += c
        big = ng_all * ns_all
        if len(big) and big.max() > 1:
            log(f"triggers with more than one entry on both sides: {len(many)}; largest {int(ng_all[big.argmax()])} x "
                f"{int(ns_all[big.argmax()])} (a large number here usually means the key does not identify a trigger; "
                f"see --match-on)", 1)
    pairs = []
    for g, _, rg, rs, d in accepted:
        gt, i, sp, j = trees[tid[rg]], int(ent[rg]), trees[tid[rs]], int(ent[rs])
        gt.ovl_id[i] = sp.ovl_id[j] = nid
        gt.partner[i], sp.partner[j] = sp.own[j], gt.own[i]
        nid += 1
        pairs.append((gt, i, sp, j))
        st = stats[gt.sample]
        dist[gt.sample].append(float(d))
        st["matched"] += 1
        if np.isfinite(gt.e[i]) and np.isfinite(sp.e[j]):
            st["matched, truth agrees" if abs(gt.e[i] - sp.e[j]) <= E_TOL else "matched, truth DISAGREES"] += 1
    for t in trees:                                           # everything else gets its own id
        free = t.ovl_id < 0
        t.ovl_id[free] = np.arange(nid, nid + free.sum())
        nid += int(free.sum())
    print(f"\n== vertex matching (same trigger, |dvtx| <= {a.vtx_tol} cm) ==")
    for sample in sorted(stats):
        d = np.array(dist[sample])
        q = f"; |dvtx| median {np.median(d):.2f}, 99% {np.percentile(d, 99):.2f} cm" if len(d) else ""
        print(f"  {sample:15s} " + ", ".join(f"{k}={v}" for k, v in sorted(stats[sample].items())) + q)
    return pairs


def ovl_cols(t):
    """The three Int_t branches of <tree>_ovl."""
    g, s = (t.own, t.partner) if t.side == "gumple" else (t.partner, t.own)
    return {"ovl_id": t.ovl_id.astype(np.int32), "ovl_gump": g.astype(np.int32), "ovl_spine": s.astype(np.int32)}

# ------------------------------------------------------------------------- 2. common systematics


def weight_friends(t):
    """Weight friends in the merged file."""
    return [f for f in t.friends if any(w in f for w in WEIGHT_TREES)]


def weight_reads(t):
    """(file, tree) of each weight friend as the merge reads it: from the inputs (reBruce trees that
    are imported later are read from their *_fakedata_slim file)."""
    out = []
    for spec in t.read_friends:
        f, tn = spec.split("::", 1) if "::" in spec else (t.files[0], spec)
        if any(w in tn for w in WEIGHT_TREES):
            out.append((f, tn))
    return out


def _sample(use, npairs):
    return use[::max(1, len(use) // npairs)][:npairs]


class PairWeights:
    """Weight vectors of the matched events that the agreement checks look at. All branches of a
    side are read in ONE ovl_tool pass per tree (instead of one process per branch and tree)."""
    def __init__(self, pairs, common, npairs_list):
        self.use = [p for p in pairs if p[0].sample.endswith("_MC") and weight_friends(p[0]) and weight_friends(p[2])]
        need, trees = defaultdict(set), {}
        for npairs in npairs_list:
            for gt, i, sp, j in _sample(self.use, npairs):
                need[("gumple", id(gt))].add(i)
                need[("spine", id(sp))].add(j)
                trees[id(gt)], trees[id(sp)] = gt, sp
        br = {"gumple": sorted({b for k in common for b in (k["gumple_branch"], k["gumple_branch"] + "_sigma")}),
              "spine": sorted({b for k in common for b in (k["spine"], k["spine"] + "_sigma")})}
        jobs = sorted(need.items(), key=lambda kv: (kv[0][0], trees[kv[0][1]].tree, trees[kv[0][1]].files))

        def read(job):
            (side, tid), ents = job
            t, ents = trees[tid], sorted(ents)
            res = TOOL.vecs_multi(t.files, t.tree, t.read_friends, br[side], ents)
            return (side, tid), {b: (None if v is None else dict(zip(ents, v))) for b, v in res.items()}
        self.vals = dict(pmap(read, jobs, "reading weights of matched events"))

    def per_pair(self, side, branch, n, npairs=5):
        """Values of `branch` (first n universes) for up to npairs matched events, on one side; None
        if a tree that holds one of those events lacks the branch."""
        sub = _sample(self.use, npairs)
        vals = np.full((len(sub), n), np.nan)
        for k, (gt, i, sp, j) in enumerate(sub):
            t, e = (gt, i) if side == "gumple" else (sp, j)
            got = self.vals[(side, id(t))].get(branch)
            if got is None:
                return None
            v = got[e][:n]
            vals[k, :len(v)] = v
        return vals


def agree(pw, k, g_idx, s_idx, npairs):
    wg = pw.per_pair("gumple", k["gumple_branch"], max(g_idx) + 1, npairs)
    ws = pw.per_pair("spine", k["spine"], max(s_idx) + 1, npairs)
    if wg is None or ws is None or not len(wg):
        return 0, float("nan")
    wg, ws = wg[:, g_idx], ws[:, s_idx]
    return len(wg), float(np.all(np.abs(wg - ws) <= 1e-4 * np.maximum(1, np.abs(ws)), axis=1).mean())


def plan_systematics(gtext, stext, gtrees, strees, pairs, a):
    """Decide shared/split per common knob and list the copies each side needs.
    A knob can only be shared if universe/knob point k is the SAME throw/point in both productions:
    otherwise the cross-analysis terms average to ~zero. So sharing requires vertex-matched events
    to carry identical weights there. A shared knob is ALWAYS written on both sides as
    shared_<knob>, on the common knob points / universes; a split one is read by each analysis
    from its own branch (Gumple's copied as gumple_<knob> where the two names clash).
    A spline whose grid lacks knob 0 (e.g. reBruce-style one-point dials, [1]) is the same knob as one
    with [0, 1] if the latter's weight at 0 is 1 in EVERY entry: PROfit inserts the CV (ratio 1) as
    the knot at 0 for a grid without 0. Such knobs are shared on their common nonzero points
    (--no-implicit-cv turns this off)."""
    extra = {b for t in strees for b in getattr(t, "fakedata_branches", ())}
    common = common_systematics(gtext, stext, extra)
    nuniv = {"gumple": defaultdict(set), "spine": defaultdict(set)}
    jobs = defaultdict(list)                                  # (side, file) -> weight trees to count in it
    for t in gtrees + strees:
        if t.n:
            for f, tn in weight_reads(t):
                jobs[(t.side, f)].append(tn)
    jobs = [(side, f, list(dict.fromkeys(tns))) for (side, f), tns in jobs.items()]
    for side, counts in pmap(lambda j: (j[0], TOOL.nuniv(j[1], j[2], [k["gumple_branch" if j[0] == "gumple" else "spine"] for k in common])),
                             jobs, "counting universes"):
        for b, n in counts.items():
            nuniv[side][b].add(n)
    plan, copies = {}, {"gumple": [], "spine": []}           # copies: (old, new, idx, sigma) per side
    pw = PairWeights(pairs, common, [a.check_pairs, 1])
    trees_of = {"gumple": gtrees, "spine": strees}

    def grids(k):
        """Knob points of a matched event on each side, or None."""
        sn, gb = k["spine"], k["gumple_branch"]
        ng, ns = nuniv["gumple"].get(gb), nuniv["spine"].get(sn)
        if not ng or not ns:
            return None
        gs = pw.per_pair("gumple", gb + "_sigma", max(ng), 1)
        ss = pw.per_pair("spine", sn + "_sigma", max(ns), 1)
        if gs is None or ss is None or not len(gs) or np.isnan(gs[0]).all() or np.isnan(ss[0]).all():
            return None
        return gs[0], ss[0]

    # one-point candidates: < 2 common points, knob 0 on exactly one side, >= 1 common nonzero point
    implicit = {}                                            # spine knob -> (side with knob 0, its branch)
    if not a.no_implicit_cv:
        for k in common:
            gr = grids(k) if k["kind"] == "spline" else None
            if gr is None:
                continue
            gs, ss = gr
            fin = lambda v: [float(x) for x in v if np.isfinite(x)]
            g0, s0 = 0.0 in fin(gs), 0.0 in fin(ss)
            common_nz = [x for x in fin(ss) if x != 0 and np.any(np.abs(gs - x) < 1e-6)]
            n_common = len([x for x in fin(ss) if np.any(np.abs(gs - x) < 1e-6)])
            if n_common < 2 and g0 != s0 and common_nz:
                implicit[k["spine"]] = ("gumple", k["gumple_branch"]) if g0 else ("spine", k["spine"])
    cv_ok = {}                                               # spine knob -> (ok, explanation)
    if implicit:
        jobs = []
        for side in ("gumple", "spine"):
            brs = sorted({b for sd, b in implicit.values() if sd == side})
            jobs += [(side, t, brs) for t in trees_of[side] if brs and weight_friends(t) and t.n]
        res = pmap(lambda j: (j[0], TOOL.cvcheck(j[1].files, j[1].tree, j[1].read_friends, j[2])), jobs,
                   "checking the weight at knob 0 (one-point knobs)")
        tot = defaultdict(lambda: [0, 0, 0.0, 0, 0])            # with0, bad, maxdev, without0, trees
        for side, r in res:
            for b, v in r.items():
                if v is None:
                    continue
                t_ = tot[(side, b)]
                t_[0] += v[0]; t_[1] += v[1]; t_[2] = max(t_[2], v[2]); t_[3] += v[3]; t_[4] += 1
        for sn, (side, b) in implicit.items():
            w0, bad, dev, wo, nt = tot[(side, b)]
            ok = nt > 0 and w0 > 0 and bad == 0 and wo == 0
            cv_ok[sn] = (ok, f"{side} weight at knob 0 is 1 in all {w0} entries ({nt} trees)" if ok else
                         f"{side} weight at knob 0 differs from 1 in {bad} of {w0} entries (largest |w-1| = {dev:.3g})"
                         + (f", {wo} entries lack knob 0" if wo else "") + (f"; {nt} trees" if nt else "; no tree has it"))
            log(f"{sn}: one-point knob, implicit CV at 0 {'ACCEPTED' if ok else 'rejected'}: {cv_ok[sn][1]}", 0)

    def split(k, why):
        gb = k["gumple_branch"]
        gname = gb if gb != k["spine"] else "gumple_" + gb
        if gname != gb:                                    # same name in both: Gumple gets its own copy
            n = max(nuniv["gumple"][gb])
            copies["gumple"].append((gb, gname, list(range(n)), None))
            if k["kind"] == "spline":
                copies["gumple"].append((gb + "_sigma", gname + "_sigma", list(range(n)), None))
        return dict(kind=k["kind"], mode="split", gumple_branch=gb, gumple_name=gname,
                    spine_name=k["spine"], in_spine_xml=k["in_spine_xml"], why=why)

    def share(k, g_idx, s_idx, sigma):
        name = "shared_" + k["spine"]                      # one rule: both analyses read the copies
        copies["gumple"].append((k["gumple_branch"], name, g_idx, sigma))
        copies["spine"].append((k["spine"], name, s_idx, sigma))
        return dict(kind=k["kind"], mode="shared", gumple_branch=k["gumple_branch"], gumple_name=name,
                    spine_name=k["spine"], shared_name=name, in_spine_xml=k["in_spine_xml"], why="")

    for k in common:
        sn, gb = k["spine"], k["gumple_branch"]
        ng, ns = nuniv["gumple"].get(gb), nuniv["spine"].get(sn)
        if not ng or not ns:
            plan[sn] = split(k, "not found on both sides")
            continue
        if k["kind"] == "covariance":
            n = min(ng | ns)
            ix = list(range(n))
            npair, frac = agree(pw, k, ix[:20], ix[:20], a.check_pairs)
            ok = npair > 0 and frac >= 0.99
            log(f"{sn}: universes {sorted(ng)} | {sorted(ns)}; matched-event check {npair} pairs, {frac:.3f} agree", 0)
            if not ok:
                plan[sn] = split(k, f"different throws ({frac:.1%} of {npair} matched events agree)")
                continue
            plan[sn] = share(k, ix, ix, None)
        else:
            gs = pw.per_pair("gumple", gb + "_sigma", max(ng), 1)
            ss = pw.per_pair("spine", sn + "_sigma", max(ns), 1)
            if gs is None or ss is None or not len(gs) or np.isnan(gs[0]).all() or np.isnan(ss[0]).all():
                plan[sn] = split(k, "no matched events or no _sigma knob values")
                continue
            gs, ss = gs[0], ss[0]
            pts = [x for x in ss if np.isfinite(x) and np.any(np.abs(gs - x) < 1e-6)]
            note = ""
            if len(pts) < 2:
                show = lambda v: [float(x) for x in v if np.isfinite(x)]
                if sn in cv_ok and cv_ok[sn][0]:
                    pts = [x for x in pts if x != 0]                 # share on the common nonzero points
                    note = f"implicit CV at knob 0: {cv_ok[sn][1]}"
                else:
                    why = f"knob points do not overlap ({show(gs)} vs {show(ss)})"
                    if sn in cv_ok:
                        why += f"; implicit CV at 0 rejected: {cv_ok[sn][1]}"
                    plan[sn] = split(k, why)
                    continue
            s_idx = [int(np.argmin(np.abs(ss - x))) for x in pts]
            g_idx = [int(np.argmin(np.abs(gs - x))) for x in pts]
            npair, frac = agree(pw, k, g_idx, s_idx, a.check_pairs)
            log(f"{sn}: knob points {[float(x) for x in gs]} | {[float(x) for x in ss]}; {npair} pairs, {frac:.3f} agree", 1)
            if not (npair > 0 and frac >= 0.99):
                why = f"weights differ at the common knob points ({frac:.1%} agree)"
                mir = [x for x in pts if np.any(np.abs(gs + x) < 1e-6)]   # does w_G(-x) == w_S(x)?
                if mir:
                    m_s = [int(np.argmin(np.abs(ss - x))) for x in mir]
                    m_g = [int(np.argmin(np.abs(gs + x))) for x in mir]
                    mpair, mfrac = agree(pw, k, m_g, m_s, a.check_pairs)
                    if mpair > 0 and mfrac >= 0.99:
                        why += (f"; they DO agree with the knob values negated ({mfrac:.1%} of {mpair}): "
                                f"one production's knob values are probably reversed")
                        log(f"WARNING: {sn}: weights agree only with the knob values negated (mirrored response)", 0)
                plan[sn] = split(k, why)
                continue
            plan[sn] = share(k, g_idx, s_idx, [float(x) for x in pts])
            if note:
                plan[sn]["note"] = note
    modes = Counter((v["kind"], v["mode"]) for v in plan.values())
    print("\n== common systematics: " + ", ".join(f"{k} {m}: {n}" for (k, m), n in sorted(modes.items())) + " ==")
    for sn, v in sorted(plan.items()):
        if v["mode"] == "split":
            print(f"  split {v['kind']:10s} {sn}: {v['why']}")
    for sn, v in sorted(plan.items()):
        if v.get("note"):
            print(f"  shared {v['kind']:9s} {sn}: {v['note']}")
    return plan, copies


def slim_of(src, a):
    """Where SPINE keeps reBruce's fake-data tree for this file: <prefix>_fakedata_slim.root."""
    prefix = re.sub(r"_(cvrw|cvmc|dirt|data)\.root$", "", os.path.basename(src))
    return CFG["spine_fakedata"].format(dir=os.path.dirname(src), prefix=prefix)


def _has_tree(file, tree):
    try:
        TOOL.names([file], tree, [], quiet=True)           # a missing tree is an answer, not an error
        return True
    except SystemExit:
        return False


def defer_fakedata(smc, a):
    """A fake-data friend that spine.xml lists but the MCFile's own file lacks (it lives in the
    *_fakedata_slim file) is set aside here and imported into the merged copy later. Also adds the
    friend for files whose slim file has one, when spine.xml does not list it. (Probes run in parallel.)"""
    if not CFG["spine_fakedata"]:
        return {}

    def probe(mc):
        src, fd, found = expand(mc["filename"])[0], mc["tree"] + "_fakedataTree", []
        friends = mc["friends"] if any("fakedata" in f for f in mc["friends"]) else mc["friends"] + [fd]
        for fr in [f for f in friends if "fakedata" in f]:
            if _has_tree(src, fr):
                continue                                     # already in the MCFile's own file
            slim = slim_of(src, a)
            if _has_tree(slim, fr):
                found.append((mc["tree"], fr, slim))
            friends = [f for f in friends if f != fr]        # no reBruce tree, or imported later
        return src, friends, found

    pending = {}
    for mc, (src, friends, found) in zip(smc, pmap(probe, smc, "looking for reBruce trees")):
        mc["friends"] = friends
        for x in found:
            pending.setdefault(src, []).append(x)
    return pending


def fakedata_setup(strees, pending):
    """SPINE's reBruce friends. Nothing is written here (the final pass does that): the slim trees to
    import are read from the slim files until then; samples covered by the same subchannels but
    without reBruce output (e.g. dirt) get no-op dials (weight 1, as reBruce writes outside a
    calculator's domain), because PROfit needs every covered file to carry the dial."""
    def look(t):
        for tree, fr, slim in pending.get(t.files[0], []):
            if tree == t.tree:
                t.import_ = (slim, fr)
                t.read_friends = t.read_friends + [f"{slim}::{fr}"]
                t.friends = t.friends + [fr]
        for f, tn in weight_reads(t):
            if "fakedata" in tn:
                t.fakedata_branches = {n for n in TOOL.names([f], tn, [])[1] if "fdwgt" in n and not n.endswith("_sigma")}
                log(f"{t.tree}: {len(t.fakedata_branches)} reBruce dials in {os.path.basename(f)}:{tn}", 1)
    pmap(look, strees, "reading the reBruce trees")
    dials = sorted({b for t in strees for b in getattr(t, "fakedata_branches", ())})
    for t in strees:
        if dials and not hasattr(t, "fakedata_branches") and weight_friends(t) and len(t.files) == 1:
            t.unit_dials = dials
            t.friends = t.friends + [t.tree + "_fakedataTree"]
            log(f"{t.tree}: no-op fake-data dials ({len(dials)}) will be added", 1)


def write_all(trees, copies, files):
    """ONE pass per merged file, in one ovl_tool process: <tree>_ovl for every tree, then SPINE's
    reBruce imports and no-op dials, then <weight tree>_sbn for the weight trees that hold at least
    one copied branch (the same set in every file of an MCFile). Returns the friends added per file."""
    need = {side: {old for old, *_ in copies[side]} for side in copies}

    def holds(item):                                          # does this weight friend hold a copied branch?
        t, fr = item
        if t.unit_dials is not None and fr == t.tree + "_fakedataTree":
            names = set(t.unit_dials) | {d + "_sigma" for d in t.unit_dials}
        else:
            f, tn = next((f, tn) for f, tn in weight_reads(t) if tn == fr)
            names = set(TOOL.names([f], tn, [])[1])
        return t, fr, bool(names & need[t.side])
    # empty trees too: PROfit requires the branches in every MCFile the knob covers, entries or not
    probes = [(t, fr) for t in trees if need[t.side] for fr in weight_friends(t)]
    sbn_of = defaultdict(list)
    for t, fr, yes in pmap(holds, probes, "finding the weight trees that hold shared knobs"):
        if yes:
            sbn_of[id(t)].append(fr)

    by_file = defaultdict(list)                               # file -> [(tree, its part of the _ovl columns)]
    for t in trees:
        cols, off = ovl_cols(t), 0
        for f, nf in zip(t.files, t.sizes):
            by_file[f].append((t, {k: v[off:off + nf] for k, v in cols.items()}))
            off += nf

    def run(item):
        f, entries = item
        dest = files.dest(f)
        reqs = [TOOL.write_req(dest, t.tree, cols) for t, cols in entries]
        fd = []
        for t, _ in entries:
            if t.import_:
                reqs.append(TOOL.import_req(dest, t.import_[0], t.import_[1], t.import_[1], t.tree))
                fd.append(t.import_[1])
            if t.unit_dials is not None:
                reqs.append(TOOL.unit_req(dest, t.tree, t.tree + "_fakedataTree", t.unit_dials))
                fd.append(t.tree + "_fakedataTree")
        sbn = [fr for t, _ in entries for fr in sbn_of[id(t)]]
        reqs += [TOOL.copy_req(dest, fr, copies[t.side]) for t, _ in entries for fr in sbn_of[id(t)]]
        TOOL.run_many(reqs)
        return f, [t.tree + "_ovl" for t, _ in entries], fd, [fr + "_sbn" for fr in sbn]
    ovl, fakedata, sbn = {}, {}, {}
    for f, o, d, b in pmap(run, sorted(by_file.items(), key=lambda kv: kv[0]), "writing the merged files"):
        ovl[f] = o
        if d:
            fakedata[f] = d
        if b:
            sbn[f] = b
    return ovl, fakedata, sbn


# ------------------------------------------------------------------------- main


def main():
    global VERBOSE, LOGFILE, JOBS, TOOL
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gumple", required=True)
    ap.add_argument("--config", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "merge_config.json"),
                    help="production-specific settings (default: merge_config.json next to this script)")
    ap.add_argument("--spine", required=True)
    for side in ("gumple", "spine"):
        ap.add_argument(f"--{side}-in-base", default=None, help="default: common directory of the XML's MCFile paths")
        ap.add_argument(f"--{side}-out-base", default=None, help="default: <in-base>/merged_gumple_spine")
        ap.add_argument(f"--{side}-keys", default=None, help="trigger key branches run,subrun,event (default: autodetect)")
        ap.add_argument(f"--{side}-vtx", default=None, help="vertex branches x,y,z in cm (default: autodetect)")
    ap.add_argument("--match-on", default="run,event", choices=["run,event", "run,subrun,event"])
    ap.add_argument("--vtx-tol", type=float, default=5.0, help="max vertex distance [cm] for one interaction (default 5)")
    ap.add_argument("--check-pairs", type=int, default=5, help="matched events used for the agreement checks")
    ap.add_argument("--write", default="both", choices=["both", "gumple", "spine"],
                    help="which side's files to copy and write friends into (both are always READ, for the matching). "
                         "'gumple' when only Gumple's files are used afterwards, e.g. the DataMC sideband: saves "
                         "copying SPINE's files")
    ap.add_argument("--no-next-hint", action="store_true",
                    help="do not print the build_combined.py hint at the end (pipelines without that step)")
    ap.add_argument("--no-implicit-cv", action="store_true",
                    help="never share a spline whose grid lacks knob 0 with one that has it (old behaviour: split)")
    ap.add_argument("--copy-chunk-mb", type=int, default=512,
                    help="files are copied in chunks of this size (default 512)")
    ap.add_argument("--copy-jobs", type=int, default=16,
                    help="concurrent copy streams, independent of -j (default 16). On a parallel file system a few "
                         "dozen streams saturate it; many more mostly add contention and slow every other read")
    ap.add_argument("--resume", action="store_true", help="reuse merged copies that already exist")
    ap.add_argument("--force", action="store_true", help="re-create merged copies from the originals")
    ap.add_argument("--manifest", default="merge_manifest.json")
    ap.add_argument("-j", "--jobs", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("-v", "--verbose", action="count", default=1)
    ap.add_argument("--log", default=None)
    ap.add_argument("--root-config", default="root-config")
    a = ap.parse_args()
    VERBOSE, JOBS = a.verbose, max(1, a.jobs)
    load_config(a.config)
    LOGFILE = open(a.log, "w") if a.log else None
    for side in ("gumple", "spine"):
        ib = (getattr(a, f"{side}_in_base") or base_of(getattr(a, side))).rstrip("/")
        setattr(a, f"{side}_in_base", ib)
        setattr(a, f"{side}_out_base", (getattr(a, f"{side}_out_base") or ib + "/merged_gumple_spine").rstrip("/"))
        log(f"{side}: {ib} -> {getattr(a, side + '_out_base')}", 0)
    TOOL = Tool(a)
    gtext, stext = open(a.gumple).read(), open(a.spine).read()
    gmc, smc = parse_mcfiles(gtext), parse_mcfiles(stext)

    stage("copies (checked up front, running in the background)")
    files = Copies(a)
    files.start(([(f, "gumple") for m in gmc for f in expand(m["filename"])] if a.write != "spine" else []) +
                ([(f, "spine") for m in smc for f in expand(m["filename"])] if a.write != "gumple" else []))

    pending = defer_fakedata(smc, a)          # reBruce trees that live in the *_fakedata_slim files
    stage("selections")
    gtrees, strees = load(gmc, "gumple", a), load(smc, "spine", a)
    stage("vertex matching")
    pairs = match(gtrees, strees, a)
    stage("SPINE fake-data dials (reBruce)")
    fakedata_setup(strees, pending)
    stage("common systematics")
    plan, copies = plan_systematics(gtext, stext, gtrees, strees, pairs, a)
    stage("writing the merged files")
    ovl, fakedata, sbn = write_all((gtrees if a.write != "spine" else []) + (strees if a.write != "gumple" else []), copies, files)
    files.finish()

    json.dump({
        "gumple_xml": os.path.abspath(a.gumple), "spine_xml": os.path.abspath(a.spine), "in_place": False,
        "gumple_in_base": a.gumple_in_base, "gumple_out_base": a.gumple_out_base,
        "spine_in_base": a.spine_in_base, "spine_out_base": a.spine_out_base,
        "files": files.done, "systematics": plan, "sbn_trees": sbn, "ovl_trees": ovl, "fakedata_trees": fakedata,
        "overlap_keys": {f"{t.mc['filename']}|{t.tree}": t.keys for t in gtrees + strees},
        "match_on": a.match_on, "vtx_tol": a.vtx_tol, "written": time.strftime("%Y-%m-%d %H:%M:%S"),
        "config_file": os.path.abspath(a.config), "config": CFG,
    }, open(a.manifest, "w"), indent=1)
    stage(f"done: {a.manifest}")
    if not a.no_next_hint:                       # the build_combined.py step of the main pipeline
        print(f"\nnext: python3 {os.path.join(os.path.dirname(os.path.abspath(__file__)), 'build_combined.py')} "
              f"--manifest {a.manifest} -o combined_gumple_spine.xml")
    shutil.rmtree(TOOL.tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
