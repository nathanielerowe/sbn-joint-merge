#!/usr/bin/env python3
"""check_caf_knobs.py -- how are the multisigma universes of a CAF ordered, and does
cafpyana's makedf/getsyst.py label them correctly?

getsyst.py names the universes of a +/- sigma knob by POSITION: 0 -> ps1, 1 -> ms1, 2 -> ps2, ...,
i.e. it assumes the knob values [+1, -1, +2, -2, +3, -3]. The CAF itself stores the knob value of
every universe (globalTree: wgts[i].map[j].vals). This prints, per knob, the stored values next to
getsyst's assumption, a few events' weights, and a physics check from the event weights: the
share of affected neutrinos / antineutrinos whose weight at the STORED +1 universe is above 1.

  python3 check_caf_knobs.py <caf.root> [more CAFs ...] [--knobs CoulombCCQE NormCCMEC ...] [--entries 2000]
  python3 check_caf_knobs.py <caf.root> ... --all        # every +/- sigma weight set in the CAF

Knobs may be given as short names (CoulombCCQE) or full names
(GENIEReWeight_SBN_v1_multisigma_CoulombCCQE). Default: CoulombCCQE plus control knobs.
Several CAFs of one production can be given (same weight sets); their events are pooled.

The order of a +/- sigma knob can only be read off the weights if the direction of +sigma is
known. Rules used (a knob matching none is listed as 'direction unknown'):
  strict     Norm*, RDecBR*   +sigma raises every affected event (normalisation / branching ratio)
  strict     CoulombCCQE      +sigma raises neutrino (mu-) events
  heuristic  Ma*, Mv*         +sigma raises MOST affected events (larger axial/vector mass)

If the stored values cannot be read (e.g. uproot cannot decode a memberwise-streamed wgts.map),
the order is INFERRED from the event weights of knobs with a known direction: NormCCMEC/NormNCMEC
scale MEC linearly (w = 1 + sigma*c, c > 0), so (w_i - 1)/|w_0 - 1| is the knob value of stored
universe i; CoulombCCQE does the same for neutrinos (+sigma raises their weight).

Physics expectations at +1 sigma (GENIE's definitions):
  NormCCMEC, NormNCMEC   scale MEC up        -> every affected event above 1 (nu and nubar)
  CoulombCCQE            stronger potential  -> nu (mu-) above 1, nubar (mu+) below 1
  others                 shape/kinematic dials; no single expected sign (compare the order only)
"""
import argparse
import sys
from collections import Counter

import numpy as np
import uproot

PREFIX = "GENIEReWeight_SBN_v1_multisigma_"
DEFAULT = ["CoulombCCQE",                                   # the knob in question
           "NormCCMEC", "NormNCMEC", "NormCCCOH", "NormNCCOH", "RDecBR1gamma", "RDecBR1eta",   # strict direction
           "MaCCRES", "MaNCRES", "MvCCRES", "MvNCRES", "MaNCEL",                               # heuristic direction
           "FrAbs_pi",                                      # direction unknown
           "VecFFCCQEshape", "DecayAngMEC"]                 # one-point controls
EXPECT = {"NormCCMEC": "all above 1", "NormNCMEC": "all above 1", "CoulombCCQE": "nu above, nubar below"}
GETSYST = [+1, -1, +2, -2, +3, -3]                          # what getsyst.py assumes for 6 universes


def find(tree, suffix):
    """The branch of `tree` whose name ends with `suffix` (flat-CAF names carry a prefix)."""
    hits = [k for k in tree.keys() if k.endswith(suffix)]
    exact = [k for k in hits if k.split("/")[-1] == suffix.split("/")[-1]]
    return (exact or hits or [None])[0]


def first_entry(tree, suffix, lib="np"):
    k = find(tree, suffix)
    if k is None:
        return None
    a = tree[k].array(library=lib, entry_stop=1)
    return a[0]


def stored_knob_values(g):
    """{pset name: (type, nuniv, [(param name, [knob value per universe])])} from globalTree."""
    names = [str(x) for x in first_entry(g, "wgts.name")]
    types = np.asarray(first_entry(g, "wgts.type"))
    nuniv = np.asarray(first_entry(g, "wgts.nuniv"))
    out = {n: (int(types[i]), int(nuniv[i]), []) for i, n in enumerate(names)}

    # flat CAF: nested vectors flattened, with "..idx" / "..length" offset branches
    m_idx, m_len = first_entry(g, "wgts.map..idx"), first_entry(g, "wgts.map..length")
    p_name = first_entry(g, "wgts.map.param.name")
    v_idx, v_len = first_entry(g, "wgts.map.vals..idx"), first_entry(g, "wgts.map.vals..length")
    vals = first_entry(g, "wgts.map.vals")
    if all(x is not None for x in (m_idx, m_len, p_name, v_idx, v_len, vals)):
        for i, n in enumerate(names):
            for j in range(int(m_idx[i]), int(m_idx[i]) + int(m_len[i])):
                v = vals[int(v_idx[j]):int(v_idx[j]) + int(v_len[j])]
                out[n][2].append((str(p_name[j]), [float(x) for x in v]))
        return out, "flat layout (..idx/..length branches)"

    # unsplit CAF: wgts.map is ONE branch holding each pset's std::vector<SRWeightMapEntry>
    k = find(g, "wgts.map")
    entries = _read_map_branch(g[k]) if k is not None else None
    if entries is None or len(entries) != len(names):
        return out, "none"
    for n, lst in zip(names, entries):
        out[n][2].extend(lst)
    return out, "unsplit wgts.map branch"


def _field(obj, name):
    """A member of a record / uproot object / dict, whichever this is."""
    for get in (lambda o: o[name], lambda o: o.member(name), lambda o: getattr(o, name)):
        try:
            return get(obj)
        except Exception:
            pass
    raise KeyError(name)


def _entry(e):
    """(param name, [knob values]) of one SRWeightMapEntry, however uproot returned it."""
    par = _field(e, "param")
    name = _field(par, "name")
    vals = _field(e, "vals")
    return str(name), [float(x) for x in vals]


def _read_map_branch(br):
    """[[(param name, [values]) per map entry] per pset] from the first entry of an unsplit map
    branch; tries awkward records first, then uproot objects. None (with diagnostics) if neither."""
    errors = []
    for lib in ("ak", "np"):
        try:
            first = br.array(library=lib, entry_stop=1)[0]
            return [[_entry(e) for e in pset] for pset in first]
        except Exception as ex:                               # keep trying, report at the end
            errors.append(f"library={lib}: {type(ex).__name__}: {ex}")
    print(f"Could not decode {br.name} (the order will be inferred from the event weights instead):")
    for attr in ("typename", "interpretation"):
        try:
            print(f"   {attr}: {getattr(br, attr)}")
        except Exception:
            pass
    for e in errors:
        print("  ", e[:300])
    try:
        print("   first entry:", repr(br.array(library="np", entry_stop=1)[0])[:800])
    except Exception as ex:
        print("   (could not read it at all:", ex, ")")
    return None


SHORT = lambda n: n.split("multisigma_", 1)[1] if "multisigma_" in n else n


def direction_rule(name):
    """How the direction of +sigma is known for a knob: (rule, description) or (None, ...)."""
    k = SHORT(name)
    if k.startswith(("Norm", "RDecBR")):
        return "strict", "+sigma raises every affected event"
    if k == "CoulombCCQE":
        return "strict-nu", "+sigma raises neutrino events"
    if k.startswith(("Ma", "Mv")):
        return "heuristic", "+sigma raises most affected events"
    return None, "direction unknown"


def infer_order(block, P, rule):
    """Knob value of each stored universe, from the weights: median over the selected events of
    (w_i - 1)/|w_0 - 1| (weights clipped at 0 excluded). Also the share of events whose own
    pattern agrees with the median one. None if no usable event."""
    sel = np.any(np.abs(block - 1) > 1e-4, axis=1) & (np.abs(block[:, 0] - 1) > 1e-4)
    if rule == "strict-nu":
        sel &= P > 0
    if not sel.any():
        return None
    r = (block[sel] - 1) / np.abs(block[sel, :1] - 1)
    r[block[sel] <= 1e-6] = np.nan
    med = np.array([np.median(c[np.isfinite(c)]) if np.isfinite(c).any() else np.nan for c in r.T])
    inferred = [int(round(x)) if np.isfinite(x) else None for x in med]
    own = np.where(np.isfinite(r), np.round(r), np.nan)                    # each event's own pattern
    ref = np.array([np.nan if i is None else i for i in inferred])
    same = np.all(np.isnan(own) | np.isnan(ref) | (own == ref), axis=1)
    return inferred, int(sel.sum()), float(same.mean())


def verdict_of(inferred, nu):
    fits = lambda ref: all(i is None or i == v for i, v in zip(inferred, ref))
    if fits(GETSYST[:nu]):
        return "CORRECT"
    if fits([-x for x in GETSYST[:nu]]):
        return "REVERSED"
    return "neither"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cafs", nargs="+")
    ap.add_argument("--knobs", nargs="+", default=None, help="knobs to check (default: CoulombCCQE plus controls)")
    ap.add_argument("--all", action="store_true", help="check every +/- sigma weight set in the CAF")
    ap.add_argument("--entries", type=int, default=2000, help="recTree entries to read per file")
    ap.add_argument("--show", type=int, default=2, help="affected events to print per knob")
    a = ap.parse_args()

    # ---- weight sets (from the first file; the others must match)
    f0 = uproot.open(a.cafs[0])
    g = f0["globalTree"]
    psets, how = stored_knob_values(g)
    if how is None:
        print("Could not find the weight sets. Branches with 'wgts' in globalTree:")
        for k in g.keys():
            if "wgts" in k:
                print("   ", k)
        sys.exit(1)
    if how == "none":
        how = "event weights only (stored knob values not readable)"
    names = list(psets)
    nuniv = np.array([psets[n][1] for n in names])
    offset = dict(zip(names, np.concatenate([[0], np.cumsum(nuniv)[:-1]])))
    total = int(nuniv.sum())
    print(f"{len(a.cafs)} CAF(s); {len(names)} weight sets, {total} universes per neutrino; knob values from the {how}")

    if a.all:
        sel_names = [n for n in names if psets[n][0] == 3 and psets[n][1] > 1]
    else:
        sel_names, missing = [], []
        for k in (a.knobs or DEFAULT):
            full = k if k in psets else PREFIX + k
            (sel_names.append(full) if full in psets else missing.append(k))
        if missing:
            print(f"  not in this CAF: {missing}. Multisigma weight sets present:")
            for n in names:
                if "multisigma" in n:
                    print(f"      {n}  (nuniv {psets[n][1]})")

    # ---- event weights, pooled over the files
    rows, pdgs = [], []
    for fn in a.cafs:
        f = f0 if fn == a.cafs[0] else uproot.open(fn)
        if fn != a.cafs[0]:
            n2 = [str(x) for x in first_entry(f["globalTree"], "wgts.name")]
            u2 = list(np.asarray(first_entry(f["globalTree"], "wgts.nuniv")))
            if n2 != names or u2 != list(nuniv):
                print(f"  skipping {fn}: different weight sets")
                continue
        r = f["recTree"]
        kw, kp = find(r, "rec.mc.nu.wgt.univ"), find(r, "rec.mc.nu.pdg")
        if kw is None:
            print(f"  {fn}: no rec.mc.nu.wgt.univ")
            continue
        w_all = r[kw].array(library="np", entry_stop=a.entries)
        p_all = r[kp].array(library="np", entry_stop=a.entries) if kp else None
        for e in range(len(w_all)):
            w = np.asarray(w_all[e], dtype=float)
            if not len(w) or len(w) % total:
                continue
            w = w.reshape(-1, total)
            pp = np.asarray(p_all[e]) if p_all is not None else np.zeros(len(w), int)
            rows.append(w)
            pdgs.append(pp if len(pp) == len(w) else np.zeros(len(w), int))
    if not rows:
        print("no neutrino weights decoded")
        sys.exit(1)
    W, P = np.vstack(rows), np.concatenate(pdgs)
    print(f"  {len(W)} neutrinos ({int((P > 0).sum())} nu, {int((P < 0).sum())} nubar)\n")

    # ---- per knob
    summary = []
    for full in sel_names:
        typ, nu, params = psets[full]
        vals = params[0][1] if params else []
        block = W[:, offset[full]:offset[full] + nu]
        moved = np.any(np.abs(block - 1) > 1e-4, axis=1)
        rule, desc = direction_rule(full)
        head_ = f"{SHORT(full)}  (type {typ}, {nu} universe(s), affected {moved.sum()}/{len(block)})"
        if typ == 0 or nu == 1:
            print(head_ + ("  multisim: no order to label" if typ == 0 else "  one-point dial: no order to label"))
            summary.append((SHORT(full), "-", 0, "-", "n/a", ""))
            continue
        print(head_)
        if vals:
            stored = verdict_of([int(round(v)) for v in vals], nu)
            print(f"    stored knob values {vals} -> getsyst {stored}")
        res = infer_order(block, P, rule) if rule else None
        if rule is None:
            print(f"    {desc}: order not inferable from the weights")
            summary.append((SHORT(full), "unknown", int(moved.sum()), "-", vals and verdict_of([int(round(v)) for v in vals], nu) or "?", ""))
        elif res is None:
            print(f"    {rule}: no usable affected event")
            summary.append((SHORT(full), rule, 0, "-", "?", ""))
        else:
            inferred, n, cons = res
            v = verdict_of(inferred, nu)
            txt = "[" + ", ".join("?" if i is None else str(i) for i in inferred) + "]"
            print(f"    {rule} ({desc}): inferred order {txt} from {n} events, {cons:.0%} of them agree -> getsyst {v}")
            summary.append((SHORT(full), rule, n, txt, v, f"{cons:.0%}"))
        for i in np.nonzero(moved)[0][:a.show]:
            print(f"      pdg {int(P[i]):4d}: weights by stored universe " + ", ".join(f"{x:.5g}" for x in block[i]))

    # ---- summary
    print("\n== summary: is getsyst.py's positional labelling (ps1, ms1, ps2, ...) right for each knob?")
    print(f"  {'knob':34s} {'rule':10s} {'events':>6s}  {'inferred order':24s} {'getsyst':9s} agree")
    for k, rule, n, txt, v, cons in summary:
        print(f"  {k:34s} {rule:10s} {n:6d}  {txt:24s} {v:9s} {cons}")
    counts = Counter(v for *_, v, _ in summary if v in ("CORRECT", "REVERSED", "neither"))
    print("  " + ", ".join(f"{v}: {c}" for v, c in sorted(counts.items())) if counts else "  no knob could be decided")


if __name__ == "__main__":
    main()
