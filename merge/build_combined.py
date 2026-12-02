#!/usr/bin/env python3
"""build_combined.py -- combined Gumple + SPINE PROfit XMLs from a make_overlap_friends.py merge.

  python3 build_combined.py --manifest merge_manifest.json -o combined_gumple_spine.xml

writes <out>_gumplemain.xml (overlap kept by Gumple), <out>_spinemain.xml (kept by SPINE) and
<out>_correlated.xml (kept by both; PROfit correlated statistics via overlap_matching_vars).
The SPINE XML must have one combined ICARUS detector (Run2/Run4 MCFiles with scale 0.4/0.6).
Production-specific settings come from the "build_combined" section of the config the merge ran
with (merge_config.json, copied into the manifest), or from --config to change them without a new merge.

How each XML is put together, from the two input XMLs and the merge's plan:
  channels      Gumple's (with two extra variables, see below) and SPINE's
  variations    SPINE's list, with shared knobs renamed to shared_<knob> and applied to both
                analyses' subchannels; then Gumple's own and split knobs
  correlations  both XMLs' (with the config's overrides), the cross-analysis pairs, and the
                correlations they imply (so the prior stays positive definite)
  MCFiles       every input MCFile, reading its merged copy, with the friends the merge added for
                its tree; the overlap is handled differently in each of the three variants
"""
import argparse, difflib, fnmatch, json, os, re
from collections import defaultdict

import numpy as np

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--manifest", required=True)
ap.add_argument("-o", "--out", default="combined_gumple_spine.xml")
ap.add_argument("--overlap-owner", default="all", choices=["gumple", "spine", "correlated", "all"])
ap.add_argument("--config", default=None,
                help="take the build_combined settings (correlations, binnings, patterns) from this config instead "
                     "of the copy in the manifest; they do not affect the merged files, so no new merge is needed")
args = ap.parse_args()
M = json.load(open(args.manifest))
G, S = open(M["gumple_xml"]).read(), open(M["spine_xml"]).read()
GIB, GOB, SIB, SOB = M["gumple_in_base"], M["gumple_out_base"], M["spine_in_base"], M["spine_out_base"]
PLAN = M["systematics"]
if args.config:
    _c = json.load(open(args.config))
    M.setdefault("config", {})
    M["config"]["build_combined"], M["config"]["spine_channels"] = _c["build_combined"], _c["spine_channels"]
    print(f"build_combined settings from {args.config} (not the manifest's copy)")
if "config" not in M:
    raise SystemExit("ERROR: this manifest predates merge_config.json; rerun make_overlap_friends.py, or pass --config")
CFG = M["config"]["build_combined"]
RHO = CFG["cross_rho"]                       # cross-analysis correlation; 1.0 makes the prior singular
SPINE_CHANNELS = "(" + "|".join(M["config"]["spine_channels"]) + ")"


# ---------------------------------------------------------------- XML helpers

def strip_comments(t):
    """The XML without its comments."""
    return re.sub(r"<!--.*?-->", "", t, flags=re.S)


def block(t, tag):
    """The first <tag>...</tag> element."""
    return re.search(rf"<{tag}\b.*?</{tag}>", t, re.S).group(0)


def blocks(t, tag):
    """Every <tag>...</tag> element."""
    return re.findall(rf"<{tag}\b.*?</{tag}>", t, re.S)


def attr(e, a):
    """The value of attribute a in element text e, or None."""
    m = re.search(rf'(?<![\w-]){a}\s*=\s*"([^"]*)"', e)
    return m.group(1) if m else None

if 'name="ICARUSRun2"' in strip_comments(S):
    raise SystemExit("ERROR: the SPINE XML still splits ICARUS into Run2/Run4 detectors; use the combined-ICARUS version")

# the merge's plan, by SPINE knob name (and by Gumple branch)
SHARED = {sn for sn, v in PLAN.items() if v["mode"] == "shared"}
SPLIT = {sn: v for sn, v in PLAN.items() if v["mode"] == "split"}
BY_GUMPLE = {v["gumple_branch"]: v for v in PLAN.values()}
SPINE_TRUTH = CFG["spine_xsec_subchannels"]                                # SPINE's flux / xsec subchannels
SHARED_REGEX = f"({CFG['gumple_xsec_subchannels']}|{SPINE_TRUTH})"           # ... and Gumple's: a shared knob


# ---------------------------------------------------------------- channels
# Gumple channels get var2 = true E (binning of the shared xsec splines) and var3 = 1D reco E,
# since PROfit needs the same number of variables in every channel.
TB = CFG["gumple_true_energy_bins"]


def gumple_channel(ch):
    """A Gumple <channel> with the two extra binnings after its True L/E one."""
    name = attr(ch.split(">", 1)[0], "name")
    if name not in CFG["gumple_reco_edges"]:
        raise SystemExit(f"ERROR: no gumple_reco_edges for Gumple channel '{name}' in the config")
    true_e = f'    <bins unit="True E [GeV]" min="{TB["min"]}" max="{TB["max"]}" nbins="{TB["nbins"]}"  plot="false"/>'
    reco = f'    <bins unit="RecoE" edges="{CFG["gumple_reco_edges"][name]}" plot="false"/>'
    return re.sub(r'(\n[^\n]*unit = "True L/E"[^\n]*)', lambda m: m.group(1) + "\n" + true_e + "\n" + reco, ch, count=1)


CHANNELS = ("\n".join(gumple_channel(ch) for ch in blocks(G, "channel")) + "\n\n" +
            "\n\n".join(blocks(S, "channel")))


# ---------------------------------------------------------------- systematics

def spine_allow(line):
    """One line of SPINE's variation list, for the combined XML."""
    m = re.search(r">([^<]*)</allowlist>", line)
    name = m.group(1).strip() if m else ""
    if name in SHARED:                                       # one knob for both analyses
        line = line.replace(f'apply_to_subchannel="{SPINE_TRUTH}"', f'apply_to_subchannel="{SHARED_REGEX}"')
        line = line.replace(f">{name}</allowlist>", f">{PLAN[name]['shared_name']}</allowlist>")
    # SPINE detector / POT / CORSIKA systematics must not reach Gumple subchannels
    for det in CFG["spine_detectors"]:
        line = line.replace(f'apply_to_subchannel="_{det}_"', f'apply_to_subchannel="_{det}_{SPINE_CHANNELS}_"')
    for old, new in CFG["spine_norm_rewrites"]:
        line = line.replace(old, new)
    return line

spine_systs = "\n".join(spine_allow(l) for l in block(S, "variation_list").split("\n")[1:-1])
# Gumple's entries: shared ones are already in SPINE's list (except reBruce dials SPINE does not list);
# split ones read Gumple's own copy; Gumple-only ones as they are. <systematic> becomes <allowlist>.
gumple_systs = []
for e in re.findall(r"<systematic\b[^>]*?(?:/>|>[^<]*</systematic>)", strip_comments(block(G, "variation_list"))):
    t = re.search(r">([^<]*)</systematic>", e)
    name = t.group(1).strip() if t else attr(e, "name")
    v = BY_GUMPLE.get(name)
    if v and v["mode"] == "shared" and not v.get("in_spine_xml", True):
        # shared knob spine.xml does not list (reBruce fake-data dials): this entry serves both analyses
        e = re.sub(rf">\s*{re.escape(name)}\s*</systematic>", f">{v['shared_name']}</systematic>", e)
        e = re.sub(r'\s*apply_to_subchannel="[^"]*"', "", e).replace("<systematic", f'<systematic apply_to_subchannel="{SHARED_REGEX}"', 1)
    elif 'type="mcstat"' in e or (v and v["mode"] == "shared"):
        continue                                             # SPINE's mcstat / shared entry serves both
    if v and v["mode"] == "split":                           # split: Gumple's own copy, labelled
        e = re.sub(rf">\s*{re.escape(name)}\s*</systematic>", f">{v['gumple_name']}</systematic>", e)
        e = re.sub(r'plotname="([^"]*)"', r'plotname="\1 (Gumple)"', e, count=1)
    e = e.replace("<systematic", "<allowlist").replace("</systematic>", "</allowlist>")
    gumple_systs.append("    " + re.sub(r'\s*smooth="[^"]*"', "", e))
VARLIST = ("<variation_list>\n" + spine_systs + "\n\n    <!-- Gumple-only and split knobs -->\n" +
           "\n".join(gumple_systs) + "\n</variation_list>")


# ---------------------------------------------------------------- correlations
# (Gumple knob, SPINE knob[, rho]): the same physical uncertainty; rho defaults to cross_rho. One knob
# may have several partners (e.g. SPINE's one SBND toroid knob and Gumple's two SBND run periods).
CROSS = [(c[0], c[1], float(c[2]) if len(c) > 2 else RHO) for c in CFG["cross_correlations"]]
CROSS += [(v["gumple_name"], sn, RHO) for sn, v in sorted(SPLIT.items()) if v["kind"] == "spline"]   # split splines
orig = [tuple(c.split()) for c in re.findall(r"<correlation>(.*?)</correlation>", G + S)]
overrides = {tuple(sorted(c[:2])): str(c[2]) for c in CFG.get("correlation_overrides", [])}
orig = [(a_, b_, overrides.get(tuple(sorted((a_, b_))), r)) for a_, b_, r in orig]           # replaced in place
orig += [(k[0], k[1], r) for k, r in overrides.items() if k not in {tuple(sorted(c[:2])) for c in orig}]   # added
known = {attr(e, "name") or re.search(r">([^<]*)<", e).group(1).strip()
         for e in re.findall(r"<allowlist\b[^>]*?(?:/>|>[^<]*</allowlist>)", strip_comments(VARLIST))}
missing = sorted({n for a_, b_, *_ in CROSS + orig for n in (a_, b_) if n not in known})   # incl. overrides
if missing:
    hint = "\n".join(f"  {n}: closest names in the XMLs: {difflib.get_close_matches(n, sorted(known), n=4, cutoff=0.5) or 'none'}"
                      for n in missing)
    raise SystemExit("ERROR: these correlations name systematics that are not in the combined XML "
                     "(update cross_correlations in the config, or the input XMLs):\n" + hint)

corr = {tuple(sorted((a_, b_))): float(r) for a_, b_, r in orig}
cross = {tuple(sorted((a_, b_))): r for a_, b_, r in CROSS}
corr.update(cross)
partners = defaultdict(list)                     # knob -> [(its cross-analysis partner, rho)]
for a_, b_, r in CROSS:
    partners[a_].append((b_, r))
    partners[b_].append((a_, r))
# A~B (an original correlation) and A~A', B~B' (cross pairs) imply A'~B = r*rho_A, A~B' = r*rho_B and
# A'~B' = r (r*rho_A*rho_B where a partner has its own rho); without them the prior is not PD.
implied = []
for (a_, b_), r in list(corr.items()):
    if (a_, b_) in cross:
        continue
    cands = [(x, b_, r * rx) for x, rx in partners[a_]] + [(a_, y, r * ry) for y, ry in partners[b_]]
    cands += [(x, y, r if rx == RHO and ry == RHO else r * rx * ry) for x, rx in partners[a_] for y, ry in partners[b_]]
    for x, y, rr in cands:
        if x != y and tuple(sorted((x, y))) not in corr:            # never a knob with itself (the diagonal is 1)
            corr[tuple(sorted((x, y)))] = round(rr, 4)
            implied.append((x, y, round(rr, 4)))
names = sorted({n for k in corr for n in k})
C = np.eye(len(names))
for (a_, b_), r in corr.items():
    C[names.index(a_), names.index(b_)] = C[names.index(b_), names.index(a_)] = r
if np.linalg.eigvalsh(C).min() <= 0:
    raise SystemExit("ERROR: the prior correlation matrix is not positive definite; check cross_correlations "
                     "(e.g. one knob correlated ~1 with two knobs that are independent of each other)")
CORRELATIONS = "\n".join([f"<!-- prior correlations: original (with config overrides), cross-analysis ({RHO} unless given), implied (keep the matrix PD) -->"] +
                         [f"<correlation>{a_} {b_} {r}</correlation>" for a_, b_, r in orig] +
                         [f"<correlation>{a_} {b_} {r}</correlation>" for a_, b_, r in CROSS] +
                         [f"<correlation>{a_} {b_} {r}</correlation>" for a_, b_, r in implied])


# ---------------------------------------------------------------- MCFiles
# Each MCFile reads its merged copy, with the friends the merge wrote for its tree. The variant decides
# what happens to events both analyses selected (OWNER_TEXT below).


def friends_from_manifest(pattern, key):
    """Friend trees the merge wrote into EVERY file of this MCFile (PROfit needs them in all)."""
    sets = {tuple(sorted(M.get(key, {}).get(f, []))) for f in M["files"] if fnmatch.fnmatch(f, pattern)}
    if len(sets) > 1:
        raise SystemExit(f"ERROR: files of {pattern} carry different {key}: {sets}; rerun the merge")
    return list(next(iter(sets))) if sets else []


NO_SYST = set(CFG.get("no_systematics_samples", []))
SAMPLE_RULES = {side: [tuple(r) for r in M["config"].get(f"{side}_samples", [])] for side in ("gumple", "spine")}


def sample_of(side, mc):
    """The merge's sample name of an MCFile (Gumple: file basename, SPINE: tree name)."""
    hdr = mc.split(">", 1)[0]
    key = os.path.basename(attr(hdr, "filename")) if side == "gumple" else attr(hdr, "treename")
    return next((name for rx, name in SAMPLE_RULES[side] if re.search(rx, key)), None)


def no_systematics(mc):
    """incl_systematics="false" on every branch: the sample enters the prediction but no weight
    systematic varies it, and PROfit requires no weight branch in its files."""
    def one(b):                           # the whole <branch>...</branch>: cut strings may contain '>'
        b = re.sub(r'\s*incl_systematics\s*=\s*"[^"]*"', "", b)
        return b.replace("<branch", '<branch incl_systematics="false"', 1)
    return re.sub(r"<branch\b.*?</branch>", lambda m: one(m.group(0)), mc, flags=re.S)


def mcfile(mc, side, owner):
    """One input MCFile for the combined XML of this overlap variant (owner)."""
    if sample_of(side, mc) in NO_SYST:
        mc = no_systematics(mc)
    hdr = mc.split(">", 1)[0]
    pattern, tree = attr(hdr, "filename"), attr(hdr, "treename")
    ib, ob = (GIB, GOB) if side == "gumple" else (SIB, SOB)
    friends = list(dict.fromkeys(re.findall(r'<friend treename="([^"]+)"', mc)))
    # The manifest lists the friend trees per FILE; a file can hold several MCFile trees (SPINE's
    # *_cvmc.root: offbeam + selected_nonmatched), so keep only the ones written for THIS tree --
    # same-named branches in another tree's friend would be read first by ROOT.
    friends += [f for f in friends_from_manifest(pattern, "fakedata_trees")
                if f not in friends and f == tree + "_fakedataTree"]                                # SPINE reBruce
    friends += [f for f in friends_from_manifest(pattern, "sbn_trees") if f[:-len("_sbn")] in friends]
    friends += [f for f in friends_from_manifest(pattern, "ovl_trees") if f == tree + "_ovl"]
    mc = re.sub(r'\s*<friend treename="[^"]+"\s*/>', "", mc)
    mc = mc.replace(f'"{pattern}"', f'"{ob + pattern[len(ib):]}"', 1)                       # merged copy
    extra = ""
    if owner == "correlated":
        keys = M["overlap_keys"][f"{pattern}|{tree}"] + ["ovl_id"]
        extra = f' overlap_matching_vars="{",".join(keys)}"'
    mc = re.sub(r"<MCFile\b([^>]*)>", lambda m: f"<MCFile{extra}{m.group(1)}>" +
                "".join(f'\n    <friend treename="{f}" />' for f in friends), mc, count=1)
    if side == "gumple":
        def branch(b):                    # two extra variables (true E, 1D reco E), and the veto
            v = re.findall(r"<variable2D>.*?</variable2D>|<variable>.*?</variable>", b)
            b = b.replace(v[1], v[1] + f"\n        <variable>{'nu_E' if 'cvwgt' in b else '0'}</variable>"
                                       "\n        <variable>nu_E_calo</variable>", 1)
            # SPINE owns the overlap: the veto is weight_2, so DetVar (include_only_weights="1") ignores it
            return b.replace("<branch", '<branch weight_2="(ovl_spine == 0)"', 1) if owner == "spine" else b
        return re.sub(r"<branch\b.*?</branch>", lambda m: branch(m.group(0)), mc, flags=re.S)
    if owner == "gumple":
        mc = re.sub(r'(additional_weight\s*=\s*)"([^"]*)"', r'\1"(\2) * (ovl_gump == 0)"', mc)
    return mc


OWNER_TEXT = {
    "gumple": "selected by both -> counted once, in the GUMPLE channel (SPINE branches: * (ovl_gump == 0))",
    "spine": "selected by both -> counted once, in the SPINE channel (Gumple branches: weight_2=\"(ovl_spine == 0)\";\n"
             " DetVar response from the full Gumple selection, applied to the Gumple-only remainder)",
    "correlated": "selected by both -> kept in BOTH channel sets; PROfit correlated statistics via\n"
                  " overlap_matching_vars=<run>,<event>,ovl_id (ovl_id pairs entries by vertex distance)",
}


def assemble(owner):
    """The whole combined XML of one overlap variant."""
    detvar = block(G, "DetVarFiles")
    if owner == "spine":
        detvar = detvar.replace("<DetVarSection", '<DetVarSection include_only_weights="1"')
    return f"""<?xml version="1.0" ?>
<!--
 Combined Gumple + SPINE XML, built by build_combined.py from {os.path.basename(M['gumple_xml'])} and
 {os.path.basename(M['spine_xml'])} (merge of {M['written']}).
 Overlap: {OWNER_TEXT[owner]}
 Same interaction: same trigger and reconstructed vertices within {M['vtx_tol']} cm.
 Common systematics: {sum(v['mode'] == 'shared' for v in PLAN.values())} shared knobs,
 {sum(v['mode'] == 'split' for v in PLAN.values())} split (splines correlated {RHO}, covariances uncorrelated).
-->

<mode name="nu" />
<detector name="SBND"   pot="1e20"/>
<detector name="ICARUS" pot="5e20"/>

{block(S, "model")}

{CHANNELS}

{block(S, "HistVarFiles")}

{VARLIST}

{chr(10).join(mcfile(m, "gumple", owner) for m in blocks(G, "MCFile"))}

{detvar}

{(chr(10) * 2).join(mcfile(m, "spine", owner) for m in blocks(S, "MCFile"))}

{CORRELATIONS}
"""


def check_paths(xml, name):
    """Report the file paths of a written XML: merged copies (all made by the merge?) and originals."""
    paths = set(re.findall(r'filename\s*=\s*"([^"]+)"', strip_comments(xml)))
    made = set(M["files"].values())
    merged = [p for p in paths if p.startswith((GOB + "/", SOB + "/"))]
    missing = [p for p in merged if not any(fnmatch.fnmatch(m, p) for m in made)]
    other = [p for p in paths if not p.startswith((GOB + "/", SOB + "/", GIB + "/", SIB + "/"))]
    print(f"  {name}: {len(merged)} merged paths ({len(merged) - len(missing)} found in the manifest), "
          f"{len(paths) - len(merged)} original" + (f"; NOT under any base: {other}" if other else ""))
    for p in missing:
        print(f"  WARNING: {p} was not created by the merge")


# ---------------------------------------------------------------- write the XML(s)

for owner in (["gumple", "spine", "correlated"] if args.overlap_owner == "all" else [args.overlap_owner]):
    name = re.sub(r"(\.xml)?$", "_correlated.xml" if owner == "correlated" else f"_{owner}main.xml", args.out, count=1)
    xml = assemble(owner)
    open(name, "w").write(xml)
    check_paths(xml, name)
print(f"common knobs: {len(SHARED)} shared, {len(SPLIT)} split; {len(CROSS)} cross-analysis + {len(implied)} implied correlations")
gumple_only = sorted(sn for sn, v in SPLIT.items() if not v.get("in_spine_xml", True))
if gumple_only:
    print(f"WARNING: {len(gumple_only)} fake-data dial(s) act on Gumple only (SPINE weights disagree): {gumple_only[:5]}")
