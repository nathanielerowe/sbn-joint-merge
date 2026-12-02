#!/usr/bin/env python3
"""make_sideband_templates.py -- non-overlapping (Gumple-only / SPINE-only) sideband versions of DataMC templates.

--side gumple (default): Gumple's rendered DataMC templates -> the GUMPLE-ONLY sideband.
--side spine           : SPINE DataMC templates            -> the SPINE-ONLY sideband.
For each template (MC and data), writes a copy with the SAME file name under --out/<SEL>/ (Gumple:
SEL = GUMP / MAPLEMP / MAPLENP from the file name) or --out/SPINE/ (SPINE), so test_datamc.sh-style
scripts run on it unchanged:
  - every MCFile reads its merged copy (from the DataMC merge's manifest) and gets the friend
    <tree>_ovl (SelectedEvents_ovl for Gumple, events/<sample>/selected_ovl for SPINE);
  - every branch gets weight_2="(ovl_spine == 0) * (ovl_gump != 0)" (Gumple side: entries SPINE did
    NOT select, in either of its channels) or "(ovl_gump == 0) * (ovl_spine != 0)" (SPINE side:
    entries neither Gumple selection kept). The second factor keeps only entries the merge tested,
    i.e. ones its selection of that side kept: a template with looser cuts cannot count untested
    entries as non-overlapping (--no-tested-check drops it). An existing weight_2 is multiplied;
  - --tree-map OLD=NEW swaps an MCFile's tree (e.g. a template's data tree for the one the merge
    matched); SPINE templates go to --out/SPINE/<their directory>/ (sbnd_run1/, icarus_run2/, ...);
  - every other file path (DetVarFiles / HistVarFiles, hist1d allowlist filename=...) gets the same
    --path-map (those are read from the originals, not merged), with a warning for any that does
    not exist;
  - DetVarSections get include_only_weights="1", as in build_combined.py's _spinemain: the DetVar
    samples are not matched, so the detector response is taken from the full Gumple selection and
    applied to the Gumple-only remainder;
  - BRANCH / BINS placeholders and commented-out blocks are left untouched.

  python3 make_sideband_templates.py --templates $OUT/GUMP/*.xml $OUT/MAPLEMP/*.xml \\
      --manifest merge_manifest_datamc.json --out $OUT_GO \\
      --path-map /exp/sbnd/data/users/nrowe/sbn-rewgted-28=/flare/.../sbn-rewgted-28
  test_datamc.sh LABEL $OUT_GO
  python3 make_sideband_templates.py --side spine --templates spine_templates/*.xml \\
      --manifest merge_manifest_datamc.json --out $OUT_SO       # needs the merge run with --write both
"""
import argparse
import fnmatch
import json
import os
import re
import sys

VETO = {"gumple": "(ovl_spine == 0)", "spine": "(ovl_gump == 0)"}
# The merge only matched entries its OWN selection of that side kept. A template whose cuts are looser
# would otherwise count never-tested entries as non-overlapping; requiring the side's own bit keeps
# only entries the merge actually tested (a no-op when the template's selection IS the merge's).
TESTED = {"gumple": "(ovl_gump != 0)", "spine": "(ovl_spine != 0)"}
WHAT = {"gumple": "Gumple-only", "spine": "SPINE-only"}


def hide_comments(t):
    """Replace every comment by a placeholder, so live blocks may contain comments (e.g. a
    commented-out alternative MCFile line) and commented-out blocks are never touched."""
    saved = []

    def keep(m):
        saved.append(m.group(0))
        return f"\x00{len(saved) - 1}\x00"
    return re.sub(r"<!--.*?-->", keep, t, flags=re.S), saved


def restore_comments(t, saved):
    return re.sub(r"\x00(\d+)\x00", lambda m: saved[int(m.group(1))], t)


def attr(e, a):
    m = re.search(rf'(?<![\w-]){a}\s*=\s*"([^"]*)"', e)
    return m.group(1) if m else None


def remap(path, maps):
    for old, new in maps:
        if path.startswith(old):
            return new + path[len(old):]
    return path


def selection_of(path, side):
    if side == "spine":                            # SPINE/<template directory>: sbnd_run1/ and icarus_run2/
        return os.path.join("SPINE", os.path.basename(os.path.dirname(os.path.abspath(path))))
    m = re.search(r"_(GUMP|MAPLEMP|MAPLENP)\.xml$", os.path.basename(path)) or re.search(r"/(GUMP|MAPLEMP|MAPLENP)/", path)
    if not m:
        sys.exit(f"ERROR: cannot tell the selection of {path}")
    return m.group(1)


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
        mc = re.sub(r"(<MCFile\b[^>]*>)", lambda m: m.group(1) + f'\n    <friend treename="{tree}_ovl" />', mc, count=1)

        def veto(b):                                       # whole <branch>...</branch>: cuts may contain '>'
            w2 = re.search(r'\s*weight_2\s*=\s*"([^"]*)"', b)
            if w2:
                return b.replace(w2.group(0), f' weight_2="({w2.group(1)}) * {veto_expr}"', 1)
            return b.replace("<branch", f'<branch weight_2="{veto_expr}"', 1)
        return re.sub(r"<branch\b.*?</branch>", lambda m: veto(m.group(0)), mc, flags=re.S)

    written, missing_dv = [], []
    for tpl in sorted(a.templates):
        sel = selection_of(tpl, side)
        part, saved = hide_comments(open(tpl).read())
        part = re.sub(r"<MCFile\b.*?</MCFile>", lambda m: rewrite_mcfile(m.group(0), tpl), part, flags=re.S)
        part = re.sub(r"<DetVarSection\b(?![^>]*include_only_weights)", '<DetVarSection include_only_weights="1"', part)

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
        if n_br != n_all:
            problems.append(f"{tpl}: vetoed {n_br} of {n_all} branches")
        text = restore_comments(part, saved)
        note = (f'<!-- {WHAT[side]} sideband (make_sideband_templates.py --side {side}): every branch '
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
        print(f"  {dest}: {n_mc} MCFile(s), {n_br} branch(es) vetoed")
    if missing_dv:
        print(f"WARNING: {len(set(missing_dv))} other file(s) (detector variations, ...) do not exist after --path-map, "
              f"e.g. {sorted(set(missing_dv))[0]}", file=sys.stderr)
    print(f"templates written under {a.out}")


if __name__ == "__main__":
    main()
