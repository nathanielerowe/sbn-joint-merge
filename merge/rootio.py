"""ROOT I/O of the merge: the ovl_tool helper (Tool) and the merged copies of the input files (Copies)."""
import hashlib
import os
import shlex
import shutil
import stat
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import common
from common import log


class Tool:
    """The interface to ovl_tool, which does all ROOT I/O.

    ovl_tool is compiled once from ovl_tool.cxx (next to this module) with the compiler ROOT was built
    with, and cached as ovl_tool_<hash of source, ROOT version, compiler>. Each request is a small
    text file of "KEY<tab>value" lines (CMD, OUT and the command's own keys); one ovl_tool process
    runs several requests in order (ROOT starts once) and writes each result to its OUT file. The
    query methods (names, eval, nuniv, vecs_multi, cvcheck) run one request and parse its result;
    the *_req methods only build a request, for run_many() in the write pass."""

    def __init__(self, a):
        self.tmp, self.n, self.lock = tempfile.mkdtemp(prefix="ovl_tool_"), 0, threading.Lock()
        self.exe = self.build(a)

    @staticmethod
    def runnable(exe):
        """Can this binary be executed here (e.g. not on a noexec file system)?"""
        try:
            subprocess.run([exe], capture_output=True, timeout=60)
            return True
        except OSError:
            return False

    def build(self, a):
        """The path of a runnable ovl_tool for this source and ROOT: cached, or compiled now."""
        here = os.path.dirname(os.path.abspath(__file__))
        src, rc = os.path.join(here, "ovl_tool.cxx"), shutil.which(a.root_config) or a.root_config
        if not os.path.exists(src):
            sys.exit(f"ERROR: {src} not found: it must sit next to rootio.py")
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
                f.write(f"CMD\t{cmd}\nVERBOSE\t{max(0, common.VERBOSE - 1)}\nOUT\t{out}\n")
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
        """One request: its output path and the process' stdout."""
        outs, stdout = self.run_many([(cmd, kv)], quiet)
        return outs[0], stdout

    # ---------------------------------------------------------------- queries

    def names(self, files, tree, friends, quiet=False):
        """(entries, {branch and leaf names}) of a chain of tree over files, with its friends."""
        out, _ = self.run("names", [("TREE", tree)] + [("FILE", f) for f in files] + [("FRIEND", x) for x in friends], quiet)
        n, names = 0, set()
        for line in open(out):
            k, _, v = line.rstrip("\n").partition("\t")
            n = int(v) if k == "N" else n
            if k == "NAME":
                names.add(v)
        return n, names

    def eval(self, file, tree, friends, exprs):
        """Every expression (TTreeFormula) at every entry: array (n expressions x n entries)."""
        out, _ = self.run("eval", [("TREE", tree), ("FILE", file)] + [("FRIEND", x) for x in friends] + [("EXPR", e) for e in exprs])
        a = np.fromfile(out, dtype="<f8")
        return a.reshape(len(exprs), a.size // len(exprs))

    def nuniv(self, file, trees, branches):
        """{branch: number of universes (vector length)} of the branches found in any of the trees."""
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

    # ---------------------------------------------------------------- write requests (for run_many)

    def write_req(self, file, tree, cols):
        """<tree>_ovl with Int_t branches {name: values}; the values go through a binary file."""
        d, base = tree.rsplit("/", 1) if "/" in tree else ("", tree)
        inp = os.path.join(self.tmp, f"cols{threading.get_ident()}_{abs(hash(file + tree))}.bin")
        with open(inp, "wb") as f:
            for v in cols.values():
                np.asarray(v, dtype="<i4").tofile(f)
        return ("write", [("FILE", file), ("DIR", d), ("NAME", base + "_ovl"), ("N", len(next(iter(cols.values())))),
                          ("IN", inp)] + [("BR", b) for b in cols])

    @staticmethod
    def import_req(file, src, srctree, outtree, maintree):
        """Copy SRCTREE of SRC into FILE as OUTTREE (entry count checked against MAINTREE)."""
        return ("import", [("FILE", file), ("SRC", src), ("SRCTREE", srctree), ("OUTTREE", outtree), ("MAINTREE", maintree)])

    @staticmethod
    def unit_req(file, tree, outtree, dials):
        """OUTTREE next to TREE with every dial at weight 1 on knob values [0, 1]."""
        return ("unitdials", [("FILE", file), ("TREE", tree), ("OUTTREE", outtree)] + [("BR", d) for d in dials])

    def copy_req(self, file, tree, items):
        """<tree>_sbn with (old, new, universe indices, knob values or None) copies, or a placeholder.
        Copies whose old branch the tree lacks are skipped by ovl_tool, so no `names` probe is needed;
        whole-vector copies are basket copies."""
        return ("trunc", [("FILE", file), ("TREE", tree), ("OUTTREE", tree + "_sbn")] +
                [("OLD", o) for o, _, _, _ in items] + [("NEW", n) for _, n, _, _ in items] +
                [("IDX", ",".join(map(str, ix))) for _, _, ix, _ in items] +
                [("SIGMA", "-" if sg is None else ",".join(repr(float(x)) for x in sg)) for *_, sg in items])


class Copies:
    """src -> <out-base>/<relative path>. All destinations are checked before any work; copies then
    run in the background, and dest() waits only for the file it is asked for.
    Files are copied in chunks (--copy-chunk-mb) that --copy-jobs workers copy concurrently, largest
    file first: one multi-GB file no longer limits the wall time to one stream's bandwidth (which on
    a parallel file system is a small fraction of the total). Each chunk is an in-kernel
    copy_file_range, or pread/pwrite where that is not available."""
    def __init__(self, a):
        self.bases = {"gumple": (a.gumple_in_base, a.gumple_out_base), "spine": (a.spine_in_base, a.spine_out_base)}
        self.a, self.done, self.pool = a, {}, None
        self.chunk = max(1, int(a.copy_chunk_mb)) << 20
        self.parts, self.final, self.locks, self.dpath = {}, {}, {}, {}

    def path(self, src, side):
        """Where the copy of src goes."""
        ib, ob = self.bases[side]
        if not src.startswith(ib + "/"):
            sys.exit(f"ERROR: {src} is not under --{side}-in-base {ib}")
        return ob + src[len(ib):]

    def start(self, needed):
        """Check every destination, then start copying [(src, side)] in the background."""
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
        """One chunk, counted for the progress report; returns when it finished."""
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
        """--resume: keep an existing copy that is at least as large as its source."""
        return self.a.resume and not self.a.force and os.path.exists(d) and os.path.getsize(d) >= os.path.getsize(s)

    @staticmethod
    def _chunk(s, partial, off, n):
        """Copy bytes [off, off + n) of s into the same place of partial; returns when it finished."""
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
        """The copy of src, once complete (waits for its chunks; a failed chunk raises)."""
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
        """Wait for every copy; report the copy rate."""
        for s in self.parts:
            self.dest(s)
        self.pool.shutdown()
        ends = [f.result() for fs in self.parts.values() for f in fs if f.result() is not None]
        if self.bytes and ends:
            dt = max(ends) - self.t0
            log(f"copies: {self.bytes / 1e9:.1f} GB in {dt:.0f} s ({self.bytes / 1e9 / max(dt, 1e-9):.2f} GB/s)", 0)
