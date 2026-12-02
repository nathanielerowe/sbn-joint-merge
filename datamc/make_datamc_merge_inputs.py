#!/usr/bin/env python3
"""make_datamc_merge_inputs.py -- inputs for a merge of the files the DataMC templates read.

The Gumple-only sideband needs ovl_spine (did SPINE also select this interaction?) on every
entry the DataMC comparisons use, MC and on-beam data. The merge provides it, as a friend in a
copy of each file, so it has to run on exactly the files the rendered DataMC templates point at.
This writes the three inputs for that merge:

  gumple_datamc_merge.xml   every MCFile of the given Gumple DataMC templates (MC, offbeam, dirt,
                            on-beam data); subchannels renamed so the merge knows the selection
                            (GUMP -> numu1p, MAPLEMP -> numuMP, as in merge_config.json)
  spine_datamc_merge.xml    SPINE's MCFiles from its analysis XML, plus its on-beam data:
                            <prefix>_data.root : events/<data dir>/<tree>, with the reconstruction
                            cuts of the same detector/run's offbeam branches (clauses with true_
                            dropped: on-beam data has no truth)
  merge_config_datamc.json  merge_config.json + data samples in both sample maps (data is only
                            matched with data) and spine_fakedata = null (no reBruce needed here)

  python3 make_datamc_merge_inputs.py --templates $OUT/GUMP/*.xml $OUT/MAPLEMP/*.xml \\
      --spine-xml spine_icarus_combined.xml --config merge_config.json \\
      --path-map /exp/sbnd/data/users/nrowe/sbn-rewgted-28=/flare/.../sbn-rewgted-28

then
  python3 make_overlap_friends.py --gumple gumple_datamc_merge.xml --spine spine_datamc_merge.xml \\
      --config merge_config_datamc.json --gumple-out-base OUT/gumple --spine-out-base OUT/spine \\
      --manifest merge_manifest_datamc.json -j 24
"""
import argparse
import glob
import json
import os
import re
import sys

SELECTION_CHANNEL = {"GUMP": "numu1p", "MAPLEMP": "numuMP", "MAPLENP": "numuNP"}
# SPINE on-beam data: offbeam tree prefix -> data directory in <prefix>_data.root
SPINE_DATA_DIRS = {"events/sbnd_offbeam/": "events/sbnd_bnblight/",
                   "events/icarus_offbeam_run2/": "events/icarus_bnblight_run2/",
                   "events/icarus_offbeam_run4/": "events/icarus_bnblight_run4/"}


def split_comments(t):
    """[(is_comment, text)] so comments (e.g. commented-out MCFiles) are left alone."""
    parts, pos = [], 0
    for m in re.finditer(r"<!--.*?-->", t, re.S):
        parts.append((False, t[pos:m.start()]))
        parts.append((True, m.group(0)))
        pos = m.end()
    parts.append((False, t[pos:]))
    return parts


def live(t):
    return "".join(s for c, s in split_comments(t) if not c)


def attr(e, a):
    m = re.search(rf'(?<![\w-]){a}\s*=\s*"([^"]*)"', e)
    return m.group(1) if m else None


def remap(path, maps):
    for old, new in maps:
        if path.startswith(old):
            return new + path[len(old):]
    return path


def selection_of(path):
    """GUMP / MAPLEMP / ... from the template's file name (*_GUMP.xml) or directory."""
    m = re.search(r"_(GUMP|MAPLEMP|MAPLENP)\.xml$", os.path.basename(path)) or re.search(r"/(GUMP|MAPLEMP|MAPLENP)/", path)
    if not m:
        sys.exit(f"ERROR: cannot tell the selection of {path} (expect *_GUMP.xml / *_MAPLEMP.xml)")
    return m.group(1)


def top_level_and(expr):
    """Split a cut string at top-level &&."""
    out, depth, cur, i = [], 0, "", 0
    while i < len(expr):
        c = expr[i]
        depth += c == "("
        depth -= c == ")"
        if depth == 0 and expr.startswith("&&", i):
            out.append(cur.strip()); cur = ""; i += 2
            continue
        cur += c; i += 1
    out.append(cur.strip())
    return [x for x in out if x]


def reco_only(expr):
    terms = [t for t in top_level_and(expr) if "true_" not in t]
    return " && ".join(terms) if terms else "1"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--templates", nargs="+", required=True, help="rendered DataMC templates (*_bash_rwt_*.xml, *data*_bash_*.xml)")
    ap.add_argument("--spine-xml", required=True)
    ap.add_argument("--config", required=True, help="merge_config.json")
    ap.add_argument("--path-map", action="append", default=[], metavar="OLD=NEW",
                    help="rewrite file paths starting with OLD (the templates' Fermilab paths) to NEW; repeatable")
    ap.add_argument("--spine-data-tree", default="selected", help="tree name inside SPINE's data directories")
    ap.add_argument("--out-gumple", default="gumple_datamc_merge.xml")
    ap.add_argument("--out-spine", default="spine_datamc_merge.xml")
    ap.add_argument("--out-config", default="merge_config_datamc.json")
    a = ap.parse_args()
    maps = [tuple(m.split("=", 1)) for m in a.path_map]
    cfg = json.load(open(a.config))
    rules = [tuple(r) for r in cfg["gumple_samples"]]
    srules = [tuple(r) for r in cfg["spine_samples"]]

    # ---------------------------------------------------------------- Gumple side
    seen, gblocks, problems, data_rules = set(), [], [], []
    for tpl in sorted(a.templates):
        sel = selection_of(tpl)
        chan = SELECTION_CHANNEL[sel]
        x = live(open(tpl).read())
        det = re.search(r'<detector name="([^"]+)"', x).group(1)          # SBND / ICARUS2 / ICARUS4
        for mc in re.findall(r"<MCFile\b.*?</MCFile>", x, re.S):
            h = mc.split(">", 1)[0]
            fn, tree = remap(attr(h, "filename"), maps), attr(h, "treename")
            if (fn, tree) in seen:
                continue
            seen.add((fn, tree))
            files = sorted(glob.glob(fn)) if any(c in fn for c in "*?[") else ([fn] if os.path.exists(fn) else [])
            if not files:
                problems.append(f"{tpl}: {fn} not found" + ("" if maps else " (pass --path-map for the Aurora location)"))
                continue
            base = os.path.basename(files[0])
            is_data = "_data" in os.path.basename(tpl)
            if is_data:                                                     # a data sample of its own
                stem = re.escape(os.path.basename(fn).split("_sbruce")[0].replace("*", ""))
                data_rules.append([f"^{stem}", f"{det}_DATA"])
            elif not any(re.search(rx, base) for rx, _ in rules):
                problems.append(f"{tpl}: {base} matches no gumple_samples rule in {a.config}")
            friends = "".join(f'\n    <friend treename="{f}" />' for f in dict.fromkeys(re.findall(r'<friend treename="([^"]+)"', mc)))
            branches = []
            for b in re.findall(r"<branch\b.*?</branch>", mc, re.S):
                sub = attr(b, "associated_subchannel")
                parts = sub.split("_")
                newsub = "_".join(parts[:2] + [chan] + parts[3:])          # nu_<det>_<channel>_<sub>
                w = attr(b, "additional_weight")
                branches.append(f'    <branch associated_subchannel="{newsub}"' + (f' additional_weight="{w}"' if w else "") +
                                ' incl_systematics="false"><variable>0</variable></branch>')
            gblocks.append(f'<!-- {sel} {det}: {os.path.basename(tpl)} -->\n<MCFile treename="{tree}" filename="{fn}">{friends}\n' +
                           "\n".join(branches) + "\n</MCFile>")
    if problems:
        sys.exit("ERROR:\n  " + "\n  ".join(problems))
    open(a.out_gumple, "w").write('<?xml version="1.0" ?>\n<!-- written by make_datamc_merge_inputs.py: '
                                  'the files of the Gumple DataMC templates, for make_overlap_friends.py -->\n'
                                  '<mode name="nu" />\n<variation_list>\n</variation_list>\n\n' + "\n\n".join(gblocks) + "\n")

    # ---------------------------------------------------------------- SPINE side
    S = live(open(a.spine_xml).read())
    smcs = re.findall(r"<MCFile\b.*?</MCFile>", S, re.S)
    out, added = [], []
    for mc in smcs:
        out.append(mc)
        h = mc.split(">", 1)[0]
        tree, fn = attr(h, "treename"), attr(h, "filename")
        for off, ddir in SPINE_DATA_DIRS.items():
            if tree.startswith(off):
                prefix = re.sub(r"_(cvrw|cvmc|dirt|data)\.root$", "", os.path.basename(fn))
                dfile = os.path.join(os.path.dirname(fn), prefix + "_data.root")
                if not os.path.exists(dfile):
                    sys.exit(f"ERROR: SPINE data file {dfile} not found")
                dtree = ddir + a.spine_data_tree
                branches = []
                for b in re.findall(r"<branch\b.*?</branch>", mc, re.S):
                    sub = re.sub(r"_intime$", "_data", attr(b, "associated_subchannel"))
                    cut = reco_only(attr(b, "additional_weight") or "1")
                    branches.append(f'    <branch associated_subchannel="{sub}" additional_weight="{cut}" incl_systematics="false">'
                                    '<variable>0</variable></branch>')
                out.append(f'<!-- on-beam data, cuts of {tree} without truth clauses -->\n'
                           f'<MCFile treename="{dtree}" filename="{dfile}">\n' + "\n".join(branches) + "\n</MCFile>")
                added.append((dtree, dfile, ddir))
    if not added:
        sys.exit("ERROR: no SPINE offbeam MCFile found to derive the data MCFiles from")
    open(a.out_spine, "w").write('<?xml version="1.0" ?>\n<!-- written by make_datamc_merge_inputs.py: SPINE MCFiles + on-beam '
                                 'data, for make_overlap_friends.py -->\n<variation_list>\n</variation_list>\n\n' + "\n\n".join(out) + "\n")

    # ---------------------------------------------------------------- config
    det_of_dir = {"events/sbnd_bnblight/": "SBND", "events/icarus_bnblight_run2/": "ICARUS2", "events/icarus_bnblight_run4/": "ICARUS4"}
    new_g = [list(r) for r in dict.fromkeys(tuple(r) for r in data_rules) if list(r) not in [list(x) for x in rules]]
    new_s = [[f"^{d}", f"{det_of_dir[d]}_DATA"] for _, _, d in added]
    cfg["gumple_samples"] = new_g + [list(r) for r in rules]              # data rules first: more specific
    cfg["spine_samples"] = new_s + [list(r) for r in srules]
    for c in SELECTION_CHANNEL.values():                                  # a new channel gets the next free bit
        if c not in cfg["gumple_channels"]:
            cfg["gumple_channels"][c] = 1 << max(v.bit_length() for v in cfg["gumple_channels"].values())
    cfg["spine_fakedata"] = None
    cfg["_datamc"] = "written by make_datamc_merge_inputs.py from " + os.path.basename(a.config) + ": data samples added, no reBruce"
    json.dump(cfg, open(a.out_config, "w"), indent=2)

    print(f"{a.out_gumple}: {len(gblocks)} Gumple MCFiles from {len(a.templates)} templates")
    print(f"{a.out_spine}: {len(smcs)} SPINE MCFiles + {len(added)} on-beam data: " + ", ".join(t for t, _, _ in added))
    print(f"{a.out_config}: data samples {sorted({r[1] for r in new_g} | {r[1] for r in new_s})}")
    print("next: python3 make_overlap_friends.py --gumple", a.out_gumple, "--spine", a.out_spine, "--config", a.out_config,
          "--gumple-out-base <OUT>/gumple --spine-out-base <OUT>/spine --manifest merge_manifest_datamc.json -j 24")


if __name__ == "__main__":
    main()
