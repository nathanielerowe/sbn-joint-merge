#!/usr/bin/env python3
"""compare_systematics.py -- which systematics does only one analysis have, and which common ones
vary different samples?

  python3 compare_systematics.py GumpleANLNov17.xml spine_icarus_combined.xml [--config merge_config.json]

Three sections:
  1. matched systematics: by the merge's own rule (same name, or Gumple's with a multisigma_ /
     multisim_ prefix) plus the config's cross_correlations pairs (same uncertainty, other names);
  2. systematics only ONE analysis has, by category;
  3. matched systematics that vary DIFFERENT samples in the two analyses (e.g. SPINE's flux/xsec
     knobs varying dirt, Gumple's not), from apply_to_subchannel, the MCFiles' subchannels,
     incl_systematics, and the config's sample maps (and no_systematics_samples, as
     build_combined.py applies it).
Needs only the Python standard library; the config defaults to merge_config.json next to this
script or in the current directory.
"""
import argparse
import json
import os
import re
import sys
from collections import defaultdict


def strip_comments(t):
    return re.sub(r"<!--.*?-->", "", t, flags=re.S)


def attr(e, a):
    m = re.search(rf'(?<![\w-]){a}\s*=\s*"([^"]*)"', e)
    return m.group(1) if m else None


def systematics(x, tag):
    out = {}
    for e in re.findall(rf"<{tag}\b[^>]*?(?:/>|>[^<]*</{tag}>)", x):
        m = re.search(rf">([^<]*)</{tag}>", e)
        name = m.group(1).strip() if m and m.group(1).strip() else attr(e, "name")
        if name:
            out[name] = dict(type=attr(e, "type") or "?", apply=attr(e, "apply_to_subchannel"), plot=attr(e, "plotname") or "")
    return out


def detector_variations(x):
    names = set()
    for blk in re.findall(r"<DetVarFiles\b.*?</DetVarFiles>", x, re.S):
        names |= set(re.findall(r'<variation\b[^>]*?\bname\s*=\s*"([^"]+)"', blk))
    return names | set(re.findall(r'<HistVarSection\b[^>]*?\bname\s*=\s*"([^"]+)"', x))


def mcfiles(x, side, rules, no_syst):
    """[(sample, [subchannels that carry systematics])] per MCFile."""
    out = []
    for mc in re.findall(r"<MCFile\b.*?</MCFile>", x, re.S):
        h = mc.split(">", 1)[0]
        key = os.path.basename(attr(h, "filename")) if side == "gumple" else attr(h, "treename")
        sample = next((n for rx, n in rules if re.search(rx, key)), key)
        subs = []
        for b in re.findall(r"<branch\b.*?</branch>", mc, re.S):
            on = (re.search(r'incl_systematics\s*=\s*"([^"]*)"', b) or [None, "true"])[1].lower() != "false"
            if on and sample not in no_syst:
                subs.append(attr(b, "associated_subchannel"))
        out.append((sample, subs))
    return out


def coverage(s, files):
    """Samples a systematic varies: MCFiles with a systematics-carrying subchannel it applies to."""
    return {smp for smp, subs in files if any(s["apply"] is None or re.search(s["apply"], c) for c in subs)}


def category(name, s, detvar):
    n = name.lower()
    if s["type"] == "mcstat":
        return "MC statistics"
    if name in detvar or s["type"].startswith("hist"):
        return "detector (varied samples / histograms)"
    if "pot" in n or "toroid" in n or "fom" in n:
        return "POT / beam exposure"
    if n.endswith("_flux"):
        return "flux"
    if n.startswith("reinteractions_") or "geant4" in n:
        return "Geant4 reinteraction"
    if "fdwgt" in n or "fakedata" in n:
        return "fake data (reBruce)"
    if s["type"] == "norm":
        return "normalisation"
    if "genie" in n:
        return "GENIE cross section"
    if any(k in n for k in ("ccqe", "mec", "zexp", "qeintf", "2p2h", "coh", "res", "dis", "pion", "nonres", "bind")):
        return "other cross section"
    return "other"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gumple_xml")
    ap.add_argument("spine_xml")
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--config", default=next((p for p in (os.path.join(here, "merge_config.json"),
                                                          os.path.join(os.path.dirname(here), "merge", "merge_config.json"),
                                                          os.path.join(os.path.dirname(here), "merge_config.json"), "merge_config.json")
                                              if os.path.exists(p)), None))
    a = ap.parse_args()
    if not a.config:
        sys.exit("ERROR: merge_config.json not found; pass --config")
    cfg = json.load(open(a.config))
    bc = cfg.get("build_combined", {})
    G, S = strip_comments(open(a.gumple_xml).read()), strip_comments(open(a.spine_xml).read())
    g, s = systematics(G, "systematic"), systematics(S, "allowlist")
    dv = detector_variations(G) | detector_variations(S)
    no_syst = set(bc.get("no_systematics_samples", []))
    gfiles = mcfiles(G, "gumple", [tuple(r) for r in cfg["gumple_samples"]], set())
    sfiles = mcfiles(S, "spine", [tuple(r) for r in cfg["spine_samples"]], set())
    gfiles_c = mcfiles(G, "gumple", [tuple(r) for r in cfg["gumple_samples"]], no_syst)
    sfiles_c = mcfiles(S, "spine", [tuple(r) for r in cfg["spine_samples"]], no_syst)

    # 1. matching
    pairs = []                                        # (gumple, spine, how)
    for gn, gs in g.items():
        sn = gn if gn in s else next((gn[len(p):] for p in ("multisigma_", "multisim_") if gn.startswith(p) and gn[len(p):] in s), None)
        if sn and "mcstat" not in (gs["type"], s[sn]["type"]):
            pairs.append((gn, sn, "same name" if sn == gn else "prefix"))
    unknown = []
    for c in bc.get("cross_correlations", []):
        if c[0] in g and c[1] in s:
            if not any(p[0] == c[0] and p[1] == c[1] for p in pairs):
                pairs.append((c[0], c[1], f"config ({c[2] if len(c) > 2 else bc.get('cross_rho', 0.99)})"))
        else:
            unknown.append(c)
    mg, ms = {p[0] for p in pairs}, {p[1] for p in pairs}
    mcstat_both = any(v["type"] == "mcstat" for v in g.values()) and any(v["type"] == "mcstat" for v in s.values())
    how = defaultdict(int)
    for p in pairs:
        how[p[2].split(" ")[0]] += 1
    print(f"Gumple {len(g)} systematics, SPINE {len(s)}; matched pairs: {len(pairs)} "
          f"({how['same']} same name, {how['prefix']} prefix, {how['config']} from cross_correlations)"
          + ("; both have MC statistics" if mcstat_both else ""))
    if unknown:
        print(f"  (config pairs naming a systematic not in these XMLs, ignored: {[tuple(c[:2]) for c in unknown]})")

    # 2. one-sided
    for side, d, matched in (("Gumple", g, mg), ("SPINE", s, ms)):
        only = sorted(n for n in d if n not in matched and not (mcstat_both and d[n]["type"] == "mcstat"))
        cats = defaultdict(list)
        for n in only:
            cats[category(n, d[n], dv)].append(n)
        print(f"\n== only in {side}: {len(only)}")
        for c in sorted(cats, key=lambda c: -len(cats[c])):
            lst = cats[c]
            shown = ", ".join(lst[:8]) + (f", ... (+{len(lst) - 8})" if len(lst) > 8 else "")
            print(f"  {c:40s} {len(lst):3d}: {shown}")

    # 3. coverage differences for matched systematics
    def weight_based(gn, sn):
        return gn not in dv and sn not in dv and g[gn]["type"] in ("spline", "covariance") and s[sn]["type"] in ("spline", "covariance")

    def diff_report(gf, sf, title):
        rows = []
        for gn, sn, h in [p for p in pairs if weight_based(p[0], p[1])]:
            cg, cs = coverage(g[gn], gf), coverage(s[sn], sf)
            if cg != cs:
                rows.append((gn, sn, sorted(cg - cs), sorted(cs - cg)))
        print(f"\n== matched weight-based systematics that vary different samples ({title}): {len(rows)}")
        groups = defaultdict(list)                   # identical (gumple-only samples, spine-only samples) -> knobs
        for gn, sn, og, os_ in rows:
            groups[(tuple(og), tuple(os_))].append(sn)
        for (og, os_), knobs in sorted(groups.items(), key=lambda kv: -len(kv[1])):
            print(f"  {len(knobs):3d} knob(s): only Gumple varies {list(og) or '-'}; only SPINE varies {list(os_) or '-'}")
            print(f"        e.g. {', '.join(knobs[:5])}{', ...' if len(knobs) > 5 else ''}")
        types = [(gn, sn, g[gn]["type"], s[sn]["type"]) for gn, sn, h in pairs if g[gn]["type"] != s[sn]["type"]]
        return types
    types = diff_report(gfiles, sfiles, "as in the two input XMLs")
    if no_syst:
        diff_report(gfiles_c, sfiles_c, f"in the combined XMLs, with no_systematics_samples = {sorted(no_syst)}")
    det = [p for p in pairs if not weight_based(p[0], p[1])]
    if det:
        print(f"\n== matched detector / bin-level systematics: {len(det)} (Gumple DetVar splines vs SPINE hist1d; "
              f"they act per bin of the subchannels their apply_to_subchannel matches, so compare those patterns)")
        for gn, sn, h in det[:20]:
            print(f"  {gn:22s} {g[gn]['type']:8s} {str(g[gn]['apply']):34s} | {sn:30s} {s[sn]['type']:7s} {s[sn]['apply']}")
    other = [t for t in types if not any(t[0] == d[0] for d in det)]
    if other:
        print(f"\n== other matched systematics with different types: {len(other)}")
        for gn, sn, tg, ts in other[:15]:
            print(f"  {gn} ({tg})  vs  {sn} ({ts})")
    norms = [(side, n, d[n]["apply"]) for side, d in (("Gumple", g), ("SPINE", s)) for n in d if d[n]["type"] == "norm"]
    if norms:
        print("\n== normalisation systematics (subchannel pattern : fractional size), by analysis:")
        for side, n, ap_ in norms:
            print(f"  {side:7s} {n}")


if __name__ == "__main__":
    main()
