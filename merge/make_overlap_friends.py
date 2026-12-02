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

Modules: this file (options, selections, matching, reBruce trees, the write pass); systematics.py
(step 2); rootio.py (ovl_tool, which does all ROOT I/O, and the copies); common.py (configuration,
logging, helpers). ovl_tool.cxx is compiled on first use (with root-config --cxx, or $CXX).

Typical use:
  python3 make_overlap_friends.py --gumple G.xml --spine S.xml --gumple-out-base OUT/g --spine-out-base OUT/s -j 24
Needs numpy and the C++ ROOT that PROfit uses (root-config on PATH).
"""
import argparse
import json
import os
import re
import shutil
import sys
import time
from collections import Counter, defaultdict

import numpy as np

import common
from common import base_of, expand, log, parse_mcfiles, pmap, sample_of, stage, weight_friends, weight_reads
from rootio import Copies, Tool
from systematics import plan_systematics


# ------------------------------------------------------------------------- selections

class Tree:
    """One MCFile's chain (files, main tree, friends) and its branch/leaf names."""
    def __init__(self, mc, side):
        self.mc, self.side, self.files = mc, side, expand(mc["filename"])
        self.tree, self.friends = mc["tree"], list(mc["friends"])   # friends in the MERGED file (what PROfit reads)
        self.read_friends = list(self.friends)   # what the merge itself reads: "tree", or "file::tree" elsewhere
        self.import_ = None                      # (slim file, tree): reBruce tree to import into the copy
        self.unit_dials = None                   # dials of a no-op fake-data tree to write into the copy
        self.n, self.names = common.TOOL.names(self.files, self.tree, self.friends)
        self.sample = sample_of(common.GUMPLE_SAMPLES if side == "gumple" else common.SPINE_SAMPLES,
                                os.path.basename(self.files[0]) if side == "gumple" else self.tree)
        if not self.sample:
            sys.exit(f"ERROR: no sample rule for {side} {self.files[0]} : {self.tree}")

    def find(self, cands, override, what):
        """The first candidate branch (or (x, y, z) tuple) the tree has; the override if given. With
        `what`, a missing one is an error that lists look-alike branch names."""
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
    res = pmap(lambda x: common.TOOL.eval(x[1], trees[x[0]].tree, trees[x[0]].friends, exprs_of[x[0]]), tasks, "evaluating")
    out = []
    for ti, t in enumerate(trees):
        parts = [r for (tj, _), r in zip(tasks, res) if tj == ti]
        full = np.concatenate(parts, axis=1) if parts else np.zeros((len(exprs_of[ti]), 0))
        t.sizes = [p.shape[1] for p in parts] or [0] * len(t.files)
        out.append(dict(zip(exprs_of[ti], full)))
    return out


def load(mcs, side, a):
    """The Trees of one side, with per entry: trigger key (t.key), vertex (t.xyz), true energy (t.e)
    and the channel bits of the branches that select it (t.own)."""
    trees = pmap(lambda mc: Tree(mc, side), mcs, f"opening {side} trees")
    sub = a.match_on == "run,subrun,event"
    exprs = []
    for t in trees:
        t.keys = [t.find(common.KEYS[k], getattr(a, f"{side}_keys", None) and getattr(a, f"{side}_keys").split(",")[i], k)
                  for i, k in enumerate(("run", "subrun", "event")) if k != "subrun" or sub]
        t.vtx = t.find(common.VERTEX, getattr(a, f"{side}_vtx"), "vtx|vertex")
        t.true_e = t.find(common.TRUE_E, None, None)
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
            t.own[sel] |= common.CHANNEL_CODE[sc.split("_")[2]]
        log(f"[{side} {t.sample}] {os.path.basename(t.files[0])} {t.tree}: {n} entries, {(t.own > 0).sum()} selected", 1)
    return trees


# ------------------------------------------------------------------------- 1. vertex matching

def _pairs_within(xg, xs, tol, block=4_000_000):
    """(d, gi, si) of every G x S pair with |dvtx| <= tol, in blocks so a large group never builds
    the full distance matrix."""
    rows = max(1, block // max(1, len(xs)))
    out = []
    for g0 in range(0, len(xg), rows):
        dd = xg[g0:g0 + rows, None, :] - xs[None, :, :]
        gi, si = np.nonzero(np.einsum("ijk,ijk->ij", dd, dd) <= tol ** 2)
        out.append((np.sqrt(np.einsum("ij,ij->i", dd[gi, si], dd[gi, si])), gi + g0, si))
    if not out:
        return np.zeros(0), np.zeros(0, np.int64), np.zeros(0, np.int64)
    return tuple(np.concatenate(x) for x in zip(*out))


def _count_close_e(eg, es, tol, block=4_000_000):
    """How many G x S pairs have true energies within tol (blocked like _pairs_within)."""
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
            free = ~g_used[r_g] & ~s_used[r_s] & (np.abs(en[r_g] - en[r_s]) <= common.E_TOL)
            for k, name in enumerate(samples):
                c = int(np.count_nonzero(free & (smp[r_g] == k)))
                if c:
                    stats[name]["truth says same, vertex did not"] += c
        for g in many:
            rows = order[start[g]:start[g] + ng_all[g] + ns_all[g]]
            G, S = rows[:ng_all[g]], rows[ng_all[g]:]
            G, S = G[~g_used[G]], S[~s_used[S]]
            c = _count_close_e(en[G], en[S], common.E_TOL) if len(G) and len(S) else 0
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
            st["matched, truth agrees" if abs(gt.e[i] - sp.e[j]) <= common.E_TOL else "matched, truth DISAGREES"] += 1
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


# ------------------------------------------------------------------------- SPINE's reBruce (fake-data) trees

def slim_of(src):
    """Where SPINE keeps reBruce's fake-data tree for this file: <prefix>_fakedata_slim.root."""
    prefix = re.sub(r"_(cvrw|cvmc|dirt|data)\.root$", "", os.path.basename(src))
    return common.CFG["spine_fakedata"].format(dir=os.path.dirname(src), prefix=prefix)


def _has_tree(file, tree):
    """Does file hold tree?"""
    try:
        common.TOOL.names([file], tree, [], quiet=True)           # a missing tree is an answer, not an error
        return True
    except SystemExit:
        return False


def defer_fakedata(smc):
    """A fake-data friend that spine.xml lists but the MCFile's own file lacks (it lives in the
    *_fakedata_slim file) is set aside here and imported into the merged copy later. Also adds the
    friend for files whose slim file has one, when spine.xml does not list it. (Probes run in parallel.)"""
    if not common.CFG["spine_fakedata"]:
        return {}

    def probe(mc):
        src, fd, found = expand(mc["filename"])[0], mc["tree"] + "_fakedataTree", []
        friends = mc["friends"] if any("fakedata" in f for f in mc["friends"]) else mc["friends"] + [fd]
        for fr in [f for f in friends if "fakedata" in f]:
            if _has_tree(src, fr):
                continue                                     # already in the MCFile's own file
            slim = slim_of(src)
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
                t.fakedata_branches = {n for n in common.TOOL.names([f], tn, [])[1] if "fdwgt" in n and not n.endswith("_sigma")}
                log(f"{t.tree}: {len(t.fakedata_branches)} reBruce dials in {os.path.basename(f)}:{tn}", 1)
    pmap(look, strees, "reading the reBruce trees")
    dials = sorted({b for t in strees for b in getattr(t, "fakedata_branches", ())})
    for t in strees:
        if dials and not hasattr(t, "fakedata_branches") and weight_friends(t) and len(t.files) == 1:
            t.unit_dials = dials
            t.friends = t.friends + [t.tree + "_fakedataTree"]
            log(f"{t.tree}: no-op fake-data dials ({len(dials)}) will be added", 1)


# ------------------------------------------------------------------------- 3. the write pass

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
            names = set(common.TOOL.names([f], tn, [])[1])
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
        reqs = [common.TOOL.write_req(dest, t.tree, cols) for t, cols in entries]
        fd = []
        for t, _ in entries:
            if t.import_:
                reqs.append(common.TOOL.import_req(dest, t.import_[0], t.import_[1], t.import_[1], t.tree))
                fd.append(t.import_[1])
            if t.unit_dials is not None:
                reqs.append(common.TOOL.unit_req(dest, t.tree, t.tree + "_fakedataTree", t.unit_dials))
                fd.append(t.tree + "_fakedataTree")
        sbn = [fr for t, _ in entries for fr in sbn_of[id(t)]]
        reqs += [common.TOOL.copy_req(dest, fr, copies[t.side]) for t, _ in entries for fr in sbn_of[id(t)]]
        common.TOOL.run_many(reqs)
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
    """Options; then copies (in the background), selections, matching, reBruce trees, systematics,
    the write pass and the manifest."""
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
    common.VERBOSE, common.JOBS = a.verbose, max(1, a.jobs)
    common.load_config(a.config)
    common.LOGFILE = open(a.log, "w") if a.log else None
    for side in ("gumple", "spine"):
        ib = (getattr(a, f"{side}_in_base") or base_of(getattr(a, side))).rstrip("/")
        setattr(a, f"{side}_in_base", ib)
        setattr(a, f"{side}_out_base", (getattr(a, f"{side}_out_base") or ib + "/merged_gumple_spine").rstrip("/"))
        log(f"{side}: {ib} -> {getattr(a, side + '_out_base')}", 0)
    common.TOOL = Tool(a)
    gtext, stext = open(a.gumple).read(), open(a.spine).read()
    gmc, smc = parse_mcfiles(gtext), parse_mcfiles(stext)

    stage("copies (checked up front, running in the background)")
    files = Copies(a)
    files.start(([(f, "gumple") for m in gmc for f in expand(m["filename"])] if a.write != "spine" else []) +
                ([(f, "spine") for m in smc for f in expand(m["filename"])] if a.write != "gumple" else []))

    pending = defer_fakedata(smc)             # reBruce trees that live in the *_fakedata_slim files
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
        "gumple_xml": os.path.abspath(a.gumple), "spine_xml": os.path.abspath(a.spine),
        "gumple_in_base": a.gumple_in_base, "gumple_out_base": a.gumple_out_base,
        "spine_in_base": a.spine_in_base, "spine_out_base": a.spine_out_base,
        "files": files.done, "systematics": plan, "sbn_trees": sbn, "ovl_trees": ovl, "fakedata_trees": fakedata,
        "overlap_keys": {f"{t.mc['filename']}|{t.tree}": t.keys for t in gtrees + strees},
        "match_on": a.match_on, "vtx_tol": a.vtx_tol, "written": time.strftime("%Y-%m-%d %H:%M:%S"),
        "config_file": os.path.abspath(a.config), "config": common.CFG,
    }, open(a.manifest, "w"), indent=1)
    stage(f"done: {a.manifest}")
    shutil.rmtree(common.TOOL.tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
