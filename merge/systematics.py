"""The systematics both analyses use: which knobs they share and which they keep apart.

A knob can only be shared if universe (or knob point) k is the SAME throw (or point) in both
productions; otherwise the cross-analysis terms of the covariance average to about zero. So a knob is
SHARED when vertex-matched events carry the same weights on the common universes / knob points:
both analyses then read it as shared_<knob>, copied on exactly those. Otherwise it is SPLIT: each
analysis reads its own branch (Gumple's copied as gumple_<knob> where the two names clash).

A spline whose grid lacks knob 0 (e.g. a one-point dial at [1]) is the same knob as one with [0, 1]
if the latter's weight at 0 is 1 in EVERY entry: PROfit inserts the CV (ratio 1) as the knot at 0 of
a grid without 0. Such knobs are shared on their common nonzero points ("implicit CV";
--no-implicit-cv turns this off).
"""
import re
from collections import Counter, defaultdict

import numpy as np

import common
from common import log, pmap, strip_comments, weight_friends, weight_reads

AGREE = 0.99      # share if at least this fraction of the checked matched events agree
SAME_W = 1e-4     # relative tolerance for "the same weight"
SAME_KNOB = 1e-6  # tolerance for "the same knob value"


def common_knobs(gtext, stext, spine_extra=()):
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


def count_universes(gtrees, strees, knobs):
    """{side: {branch: {vector lengths found}}} of the knobs, over every weight tree of every input."""
    nuniv = {"gumple": defaultdict(set), "spine": defaultdict(set)}
    jobs = defaultdict(list)                                  # (side, file) -> weight trees to count in it
    for t in gtrees + strees:
        if t.n:
            for f, tn in weight_reads(t):
                jobs[(t.side, f)].append(tn)
    jobs = [(side, f, list(dict.fromkeys(tns))) for (side, f), tns in jobs.items()]

    def count(job):
        side, f, tns = job
        return side, common.TOOL.nuniv(f, tns, [k["gumple_branch" if side == "gumple" else "spine"] for k in knobs])
    for side, counts in pmap(count, jobs, "counting universes"):
        for b, n in counts.items():
            nuniv[side][b].add(n)
    return nuniv


class PairWeights:
    """Weight vectors of the matched MC events the agreement checks look at: an even sample of the
    matched pairs. All knob branches of a side are read in ONE ovl_tool pass per tree."""

    def __init__(self, pairs, knobs, npairs_list):
        self.use = [p for p in pairs if p[0].sample.endswith("_MC") and weight_friends(p[0]) and weight_friends(p[2])]
        need, trees = defaultdict(set), {}
        for npairs in npairs_list:
            for gt, i, sp, j in self.sample(npairs):
                need[("gumple", id(gt))].add(i)
                need[("spine", id(sp))].add(j)
                trees[id(gt)], trees[id(sp)] = gt, sp
        br = {"gumple": sorted({b for k in knobs for b in (k["gumple_branch"], k["gumple_branch"] + "_sigma")}),
              "spine": sorted({b for k in knobs for b in (k["spine"], k["spine"] + "_sigma")})}
        jobs = sorted(need.items(), key=lambda kv: (kv[0][0], trees[kv[0][1]].tree, trees[kv[0][1]].files))

        def read(job):
            (side, tid), ents = job
            t, ents = trees[tid], sorted(ents)
            res = common.TOOL.vecs_multi(t.files, t.tree, t.read_friends, br[side], ents)
            return (side, tid), {b: (None if v is None else dict(zip(ents, v))) for b, v in res.items()}
        self.vals = dict(pmap(read, jobs, "reading weights of matched events"))

    def sample(self, npairs):
        """An even sample of up to npairs matched pairs (the same pairs every time)."""
        return self.use[::max(1, len(self.use) // npairs)][:npairs]

    def per_pair(self, side, branch, n, npairs=5):
        """Values of `branch` (first n universes) at the sampled matched events of one side: an array
        (pairs x n, NaN beyond a shorter vector); None if a tree holding one of them lacks the branch."""
        sub = self.sample(npairs)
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
    """(checked pairs, fraction of them whose Gumple weights at g_idx equal SPINE's at s_idx)."""
    wg = pw.per_pair("gumple", k["gumple_branch"], max(g_idx) + 1, npairs)
    ws = pw.per_pair("spine", k["spine"], max(s_idx) + 1, npairs)
    if wg is None or ws is None or not len(wg):
        return 0, float("nan")
    wg, ws = wg[:, g_idx], ws[:, s_idx]
    return len(wg), float(np.all(np.abs(wg - ws) <= SAME_W * np.maximum(1, np.abs(ws)), axis=1).mean())


def knob_grids(pw, nuniv, k):
    """Knob values (_sigma) at a matched event, (Gumple's, SPINE's); None if either is missing."""
    sn, gb = k["spine"], k["gumple_branch"]
    ng, ns = nuniv["gumple"].get(gb), nuniv["spine"].get(sn)
    if not ng or not ns:
        return None
    gs = pw.per_pair("gumple", gb + "_sigma", max(ng), 1)
    ss = pw.per_pair("spine", sn + "_sigma", max(ns), 1)
    if gs is None or ss is None or not len(gs) or np.isnan(gs[0]).all() or np.isnan(ss[0]).all():
        return None
    return gs[0], ss[0]


def finite(v):
    """The finite knob values of a grid, as floats."""
    return [float(x) for x in v if np.isfinite(x)]


def common_points(gs, ss):
    """SPINE's knob values that Gumple's grid also has, in SPINE's order."""
    return [x for x in ss if np.isfinite(x) and np.any(np.abs(gs - x) < SAME_KNOB)]


def implicit_cv_checks(knobs, grid, trees_of):
    """{spine knob: (ok, explanation)} for the one-point candidates: fewer than 2 common points, knob
    0 on exactly one side, at least one common nonzero point. A candidate is ok if that side's weight
    at knob 0 is 1 in every entry of every tree (ovl_tool cvcheck)."""
    implicit = {}                                            # spine knob -> (side with knob 0, its branch)
    for k in knobs:
        if grid.get(k["spine"]) is None:
            continue
        gs, ss = grid[k["spine"]]
        g0, s0, pts = 0.0 in finite(gs), 0.0 in finite(ss), common_points(gs, ss)
        if len(pts) < 2 and g0 != s0 and any(x != 0 for x in pts):
            implicit[k["spine"]] = ("gumple", k["gumple_branch"]) if g0 else ("spine", k["spine"])
    cv_ok = {}
    if not implicit:
        return cv_ok
    jobs = []
    for side in ("gumple", "spine"):
        brs = sorted({b for sd, b in implicit.values() if sd == side})
        jobs += [(side, t, brs) for t in trees_of[side] if brs and weight_friends(t) and t.n]
    res = pmap(lambda j: (j[0], common.TOOL.cvcheck(j[1].files, j[1].tree, j[1].read_friends, j[2])), jobs,
               "checking the weight at knob 0 (one-point knobs)")
    tot = defaultdict(lambda: [0, 0, 0.0, 0, 0])            # with knob 0, bad, max |w-1|, without knob 0, trees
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
    return cv_ok


def plan_systematics(gtext, stext, gtrees, strees, pairs, a):
    """({spine knob: plan entry}, {side: [(old branch, new branch, universe indices, knob values or
    None)]}): shared or split for every common knob, and the copies each side's _sbn trees need."""
    extra = {b for t in strees for b in getattr(t, "fakedata_branches", ())}
    knobs = common_knobs(gtext, stext, extra)
    nuniv = count_universes(gtrees, strees, knobs)
    pw = PairWeights(pairs, knobs, [a.check_pairs, 1])
    grid = {k["spine"]: knob_grids(pw, nuniv, k) for k in knobs if k["kind"] == "spline"}
    cv_ok = {} if a.no_implicit_cv else implicit_cv_checks(knobs, grid, {"gumple": gtrees, "spine": strees})
    plan, copies = {}, {"gumple": [], "spine": []}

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
        name = "shared_" + k["spine"]                      # both analyses read the copies
        copies["gumple"].append((k["gumple_branch"], name, g_idx, sigma))
        copies["spine"].append((k["spine"], name, s_idx, sigma))
        return dict(kind=k["kind"], mode="shared", gumple_branch=k["gumple_branch"], gumple_name=name,
                    spine_name=k["spine"], shared_name=name, in_spine_xml=k["in_spine_xml"], why="")

    for k in knobs:
        sn, gb = k["spine"], k["gumple_branch"]
        ng, ns = nuniv["gumple"].get(gb), nuniv["spine"].get(sn)
        if not ng or not ns:
            plan[sn] = split(k, "not found on both sides")
            continue
        if k["kind"] == "covariance":                      # the common universes: the first min(n)
            ix = list(range(min(ng | ns)))
            npair, frac = agree(pw, k, ix[:20], ix[:20], a.check_pairs)
            log(f"{sn}: universes {sorted(ng)} | {sorted(ns)}; matched-event check {npair} pairs, {frac:.3f} agree", 0)
            if not (npair > 0 and frac >= AGREE):
                plan[sn] = split(k, f"different throws ({frac:.1%} of {npair} matched events agree)")
                continue
            plan[sn] = share(k, ix, ix, None)
            continue
        # spline: the common knob points
        if grid[sn] is None:
            plan[sn] = split(k, "no matched events or no _sigma knob values")
            continue
        gs, ss = grid[sn]
        pts, note = common_points(gs, ss), ""
        if len(pts) < 2:
            if sn in cv_ok and cv_ok[sn][0]:
                pts = [x for x in pts if x != 0]                 # share on the common nonzero points
                note = f"implicit CV at knob 0: {cv_ok[sn][1]}"
            else:
                why = f"knob points do not overlap ({finite(gs)} vs {finite(ss)})"
                if sn in cv_ok:
                    why += f"; implicit CV at 0 rejected: {cv_ok[sn][1]}"
                plan[sn] = split(k, why)
                continue
        s_idx = [int(np.argmin(np.abs(ss - x))) for x in pts]
        g_idx = [int(np.argmin(np.abs(gs - x))) for x in pts]
        npair, frac = agree(pw, k, g_idx, s_idx, a.check_pairs)
        log(f"{sn}: knob points {[float(x) for x in gs]} | {[float(x) for x in ss]}; {npair} pairs, {frac:.3f} agree", 1)
        if not (npair > 0 and frac >= AGREE):
            why = f"weights differ at the common knob points ({frac:.1%} agree)"
            mir = [x for x in pts if np.any(np.abs(gs + x) < SAME_KNOB)]   # does w_G(-x) == w_S(x)?
            if mir:
                m_s = [int(np.argmin(np.abs(ss - x))) for x in mir]
                m_g = [int(np.argmin(np.abs(gs + x))) for x in mir]
                mpair, mfrac = agree(pw, k, m_g, m_s, a.check_pairs)
                if mpair > 0 and mfrac >= AGREE:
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
