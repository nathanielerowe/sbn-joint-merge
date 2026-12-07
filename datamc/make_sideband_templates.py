#!/usr/bin/env python3
"""make_sideband_templates.py -- sideband versions of DataMC templates: Gumple-only or SPINE-only.

With --no-veto it writes the FULL selections instead, on the same merged files and with the same
layout and labels (minus "-only"), for comparisons of the sideband with the whole selection.

Detector systematics are kept, as in the combined-fit XMLs: their responses come from each analysis's
full selection, so for a sideband they are an approximation (its events are not a random subset of the
selection), and they only hold for variables the responses were evaluated in (Gumple's DetVar samples:
any variable; SPINE's histograms: their own variable). --no-detsys removes them: DetVar sections and the
entries they feed (Gumple), hist1d / hist2d entries and HistVar sections (SPINE), and correlations
involving them.

Normally run by run_datamc_sidebands.sh, after the DataMC merge. For each template (MC and data) it
writes a copy with the SAME file name, so the plotting runs on it unchanged:
  --side gumple  Gumple's rendered templates -> --out/<SEL>/ (SEL = GUMP / MAPLEMP / MAPLENP)
  --side spine   SPINE templates             -> --out/SPINE/<template directory>/

In each copy:
  - every MCFile reads its merged copy (from the merge's manifest) with the friend <tree>_ovl;
  - every branch gets the veto as weight_2 (multiplied with an existing one):
      Gumple-only  (ovl_spine == 0) * (ovl_gump != 0)   SPINE did not select it, in either channel
      SPINE-only   (ovl_gump == 0) * (ovl_spine != 0)   neither Gumple selection kept it
    The second factor keeps only entries the merge actually tested (ones its selection of that side
    kept), so a template with looser cuts cannot count untested entries as non-overlapping
    (--no-tested-check drops it);
  - the detector gets plotname="Gumple <name> <SEL>" or "SPINE <name>", so every plot title says
    which analysis (and Gumple selection) it shows, like SPINE's channel names do (PROfit's Data/MC
    plots ignore a channel's plotname; the names themselves stay);
  - DetVarSections get include_only_weights="1": the DetVar samples are not matched, so their
    detector response is taken from the full Gumple selection and applied to the sideband;
  - other file paths (DetVarFiles, HistVarFiles, hist1d entries) get --path-map only: those files
    are read as they are, not merged;
  - --tree-map OLD=NEW swaps an MCFile's tree (e.g. an external template's data tree);
  - BRANCH / BINS placeholders and comments are left untouched.

  python3 make_sideband_templates.py --templates $OUT/GUMP/*.xml $OUT/MAPLEMP/*.xml \\
      --manifest merge_manifest_datamc.json --out $OUT_GO
  python3 make_sideband_templates.py --side spine --templates spine_templates/*/*.xml \\
      --manifest merge_manifest_datamc.json --out $OUT_SO       # needs the merge run with --write both
"""
import argparse
import fnmatch
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_datamc_merge_inputs import attr, remap, selection_of as gumple_selection    # noqa: E402

VETO = {"gumple": "(ovl_spine == 0)", "spine": "(ovl_gump == 0)"}
# The merge only matched entries its OWN selection of that side kept. A template whose cuts are looser
# would otherwise count never-tested entries as non-overlapping; requiring the side's own bit keeps
# only entries the merge actually tested (a no-op when the template's selection IS the merge's).
TESTED = {"gumple": "(ovl_gump != 0)", "spine": "(ovl_spine != 0)"}
WHAT = {"gumple": "Gumple-only", "spine": "SPINE-only"}
ANALYSIS = {"gumple": "Gumple", "spine": "SPINE"}       # prefixed to the detector's plot name


def hide_comments(t):
    """Replace every comment by a placeholder, so live blocks may contain comments (e.g. a
    commented-out alternative MCFile line) and commented-out blocks are never touched."""
    saved = []

    def keep(m):
        saved.append(m.group(0))
        return f"\x00{len(saved) - 1}\x00"
    return re.sub(r"<!--.*?-->", keep, t, flags=re.S), saved


def restore_comments(t, saved):
    """Undo hide_comments."""
    return re.sub(r"\x00(\d+)\x00", lambda m: saved[int(m.group(1))], t)


def label_detectors(text, analysis, selection=""):
    """Every <detector> gets plotname="<analysis> <its plot name or name>[ <selection>]", so the plots
    say which analysis (and, for Gumple, whose selections are separate files with one "numu"
    channel, which selection) they show: PROfit's Data/MC plots title each channel "<mode>
    <detector plot name> <channel name>" and do not use a channel's own plotname. The names
    themselves are untouched (subchannel names and the systematics' patterns are built from them).
    Idempotent."""
    def one(m):
        tag = m.group(0)
        old = attr(tag, "plotname")
        if old is not None and old.startswith(analysis + " "):
            return tag
        label = f"{analysis} {old if old is not None else attr(tag, 'name')}" + (f" {selection}" if selection else "")
        if old is not None:
            return tag.replace(f'"{old}"', f'"{label}"', 1)
        return re.sub(r"(\bname\s*=\s*\"[^\"]*\")", lambda n: f'{n.group(1)} plotname="{label}"', tag, count=1)
    return re.sub(r"<detector\b[^>]*>", one, text)


def strip_detsys(text):
    """(text without detector systematics, their names). Removes the DetVarFiles / HistVarFiles blocks,
    the variation-list entries they feed or that are hist1d / hist2d, and correlations naming them.
    Works on text whose comments are hidden."""
    names = set()
    for blk in re.findall(r"<DetVarFiles\b.*?</DetVarFiles>", text, re.S):
        names |= set(re.findall(r'<variation\b[^>]*?\bname\s*=\s*"([^"]+)"', blk))
    names |= set(re.findall(r'<HistVarSection\b[^>]*?\bname\s*=\s*"([^"]+)"', text))
    text = re.sub(r"\s*<(DetVarFiles|HistVarFiles)\b.*?</\1>", "", text, flags=re.S)

    def entry(m):                                          # one <systematic>/<allowlist> of the variation list
        e = m.group(0)
        inner = re.search(r">\s*([^<]*?)\s*</", e)
        name = attr(e, "name") or (inner.group(1) if inner else "")
        if name in names or attr(e, "type") in ("hist1d", "hist2d"):
            names.add(name)
            return ""
        return e
    text = re.sub(r"\s*<(systematic|allowlist)\b[^>]*?(?:/>|>[^<]*</\1>)", entry, text)
    text = re.sub(r"\s*<correlation>\s*(\S+)\s+(\S+)\s+[^<]*</correlation>",
                  lambda m: "" if m.group(1) in names or m.group(2) in names else m.group(0), text)
    return text, names


def selection_of(path, side):
    """Output subdirectory: GUMP / MAPLEMP / ... for Gumple, SPINE/<template directory> for SPINE."""
    if side == "spine":                            # sbnd_run1/, icarus_run2/, ...
        return os.path.join("SPINE", os.path.basename(os.path.dirname(os.path.abspath(path))))
    return gumple_selection(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--templates", nargs="+", required=True)
    ap.add_argument("--manifest", required=True, help="manifest of the DataMC merge")
    ap.add_argument("--out", required=True, help="output directory; files go to <out>/<SEL>/<same name>")
    ap.add_argument("--side", default="gumple", choices=["gumple", "spine"],
                    help="whose templates these are: gumple -> Gumple-only sideband, spine -> SPINE-only sideband")
    ap.add_argument("--path-map", action="append", default=[], metavar="OLD=NEW",
                    help="rewrite file paths starting with OLD (MCFiles, DetVar / HistVar files); repeatable, the "
                         "first matching one applies, so give specific files before whole directories")
    ap.add_argument("--tree-map", action="append", default=[], metavar="OLD=NEW",
                    help="use tree NEW wherever a template's MCFile reads tree OLD (e.g. a data tree name); repeatable")
    ap.add_argument("--no-veto", action="store_true",
                    help="the full selection: no veto, DetVar sections as they are; detector labelled "
                         "\"Gumple ...\" / \"SPINE ...\" instead of \"Gumple-only ...\" / \"SPINE-only ...\"")
    ap.add_argument("--no-detsys", action="store_true",
                    help="remove the detector systematics (kept by default: full-selection responses, an "
                         "approximation for a sideband)")
    ap.add_argument("--no-tested-check", action="store_true",
                    help="veto only on the other side's flag, also keeping entries the merge's selection of this "
                         "side never tested (only correct if the templates use exactly the merge's selection)")
    a = ap.parse_args()
    maps = [tuple(m.split("=", 1)) for m in a.path_map]
    M = json.load(open(a.manifest))
    side = a.side
    veto_expr = VETO[side] if a.no_tested_check else f"{VETO[side]} * {TESTED[side]}"
    tmaps = dict(m.split("=", 1) for m in a.tree_map)
    gib, gob = M[f"{side}_in_base"], M[f"{side}_out_base"]
    if not any(f.startswith(gib + "/") and M["files"][f].startswith(gob + "/") for f in M["files"]):
        sys.exit(f"ERROR: the manifest has no merged {side} files: rerun the merge with --write both (or --write {side})")
    problems = []

    def rewrite_mcfile(mc, tpl):
        """One MCFile: merged copy, its _ovl friend, the veto on every branch."""
        hdr = mc.split(">", 1)[0]
        src = remap(attr(hdr, "filename"), maps)
        if not src.startswith(gib + "/"):
            problems.append(f"{tpl}: {src} is not under the merge's {side} input base {gib}")
            return mc
        srcs = [f for f in M["files"] if fnmatch.fnmatch(f, src)]
        old_tree = attr(hdr, "treename")
        tree = tmaps.get(old_tree, old_tree)
        if tree != old_tree:
            mc = re.sub(r'(treename\s*=\s*")' + re.escape(old_tree) + '"', lambda m: m.group(1) + tree + '"', mc, count=1)
        missing = [f for f in srcs if tree + "_ovl" not in M["ovl_trees"].get(f, [])]
        if not srcs or missing:
            problems.append(f"{tpl}: {src} " + ("was not in the merge" if not srcs else f"lacks {tree}_ovl in {missing[:2]}"))
            return mc
        dest = gob + src[len(gib):]
        mc = mc.replace(f'"{attr(hdr, "filename")}"', f'"{dest}"', 1)
        if a.no_veto:                                      # the full selection: only the merged file
            return mc
        mc = re.sub(r"(<MCFile\b[^>]*>)", lambda m: m.group(1) + f'\n    <friend treename="{tree}_ovl" />', mc, count=1)

        def veto(b):                                       # whole <branch>...</branch>: cuts may contain '>'
            w2 = re.search(r'\s*weight_2\s*=\s*"([^"]*)"', b)
            if w2:
                return b.replace(w2.group(0), f' weight_2="({w2.group(1)}) * {veto_expr}"', 1)
            return b.replace("<branch", f'<branch weight_2="{veto_expr}"', 1)
        return re.sub(r"<branch\b.*?</branch>", lambda m: veto(m.group(0)), mc, flags=re.S)

    written, missing_dv, detsys_dropped = [], [], set()
    for tpl in sorted(a.templates):
        sel = selection_of(tpl, side)
        part, saved = hide_comments(open(tpl).read())
        part = re.sub(r"<MCFile\b.*?</MCFile>", lambda m: rewrite_mcfile(m.group(0), tpl), part, flags=re.S)
        if not a.no_veto:
            part = re.sub(r"<DetVarSection\b(?![^>]*include_only_weights)", '<DetVarSection include_only_weights="1"', part)
        if a.no_detsys:
            part, dropped = strip_detsys(part)
            detsys_dropped.update(dropped)
        label = ANALYSIS[side] if a.no_veto else WHAT[side]   # "Gumple" / "Gumple-only"
        part = label_detectors(part, label, sel if side == "gumple" else "")

        # every other file path (DetVarFiles / HistVarFiles sections, hist1d allowlist entries, ...):
        # originals, not merged, so only the path map. MCFile blocks already point at merged copies.
        def remap_attr(f):
            new = remap(f.group(2), maps)
            if new != f.group(2) and not any(c in new for c in "*?[") and not os.path.exists(new):
                missing_dv.append(new)
            return f.group(1) + new + f.group(3)
        blocks = []
        part = re.sub(r"<MCFile\b.*?</MCFile>", lambda m: (blocks.append(m.group(0)), f"\x01{len(blocks) - 1}\x01")[1], part, flags=re.S)
        part = re.sub(r'(\bfilename\s*=\s*")([^"]+)(")', remap_attr, part)
        part = re.sub(r"\x01(\d+)\x01", lambda m: blocks[int(m.group(1))], part)
        n_mc = len(re.findall(r"<MCFile\b", part))
        n_br = len(re.findall(r'weight_2="[^"]*' + re.escape(veto_expr[1:-1]), part))
        n_all = len(re.findall(r"<branch\b", part))
        if not a.no_veto and n_br != n_all:
            problems.append(f"{tpl}: vetoed {n_br} of {n_all} branches")
        text = restore_comments(part, saved)
        note = (f'<!-- full {ANALYSIS[side]} selection (make_sideband_templates.py --side {side} --no-veto), '
                f'files from the DataMC merge -->' if a.no_veto else
                f'<!-- {WHAT[side]} sideband (make_sideband_templates.py --side {side}): every branch '
                f'weight_2="{veto_expr}", files from the DataMC merge -->')
        if re.search(r"<\?xml[^>]*\?>", text):                # after the declaration, wherever it sits
            text = re.sub(r"(<\?xml[^>]*\?>)", lambda m: m.group(1) + "\n" + note, text, count=1)
        else:
            text = note + "\n" + text
        written.append((os.path.join(a.out, sel, os.path.basename(tpl)), text, n_mc, n_br))
    if problems:                                           # nothing is written unless every template is fine
        sys.exit("ERROR (nothing written):\n  " + "\n  ".join(problems))
    for dest, text, n_mc, n_br in written:
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        open(dest, "w").write(text)
        print(f"  {dest}: {n_mc} MCFile(s), " + ("full selection" if a.no_veto else f"{n_br} branch(es) vetoed"))
    if missing_dv:
        print(f"WARNING: {len(set(missing_dv))} other file(s) (detector variations, ...) do not exist after --path-map, "
              f"e.g. {sorted(set(missing_dv))[0]}", file=sys.stderr)
    if detsys_dropped:
        print(f"  detector systematics removed: {', '.join(sorted(detsys_dropped))}")
    print(f"templates written under {a.out}")


if __name__ == "__main__":
    main()
