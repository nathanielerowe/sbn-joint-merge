#!/usr/bin/env python3
"""make_spine_datamc_templates.py -- SPINE Data/MC templates from SPINE's analysis XML.

The SPINE counterpart of the rendered Gumple DataMC templates, generated from the SAME XML the
DataMC merge takes SPINE's selection from, so the SPINE-only sideband is consistent by construction.
For each detector/run (from the MCFiles' file names: sbnd_run1, icarus_run2, icarus_run4) it writes

  <out>/<run>/spine_bash_rwt_<run>.xml   MC: that run's MCFiles (MC, dirt, offbeam, MC cosmics) with
                                         their cuts, friends and subchannels; SPINE's channels
  <out>/<run>/spine_data_bash_<run>.xml  data: <run>_data.root, the offbeam branches' cuts without the
                                         truth clauses (the sample the merge matched)

laid out like the Gumple ones: a BINS placeholder in each channel plus True L/E and True E, and
every branch's variables are BRANCH, true L/E, true E (the model uses L/E, variable 1). Fill
BRANCH / BINS like the Gumple templates (plot_datamc_sidebands.sh --side spine does).

Systematics (--systematics): "weights" (default) keeps SPINE's weight-based ones (flux / xsec splines
and covariances, normalisations, MC statistics) that apply to this run's subchannels, and their
correlations. The histogram detector systematics (hist1d / hist2d, HistVarFiles) are dropped: they
are ratios binned in the analysis variable and would be wrong for any other plotted variable.
"none" drops all systematics. Each run's MC is used at scale 1 (a run-combined XML scales them).

  python3 make_spine_datamc_templates.py --spine-xml spine_icarus_combined.xml --out spine_templates
"""
import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_datamc_merge_inputs import SPINE_DATA_DIRS, attr, live, reco_only    # noqa: E402  (same rules as the merge)

TRUE_BINS = ('    <bins unit = "True L/E" min="0" max="3" nbins="300" plot="false"/>\n'
             '    <bins unit = "True E [GeV]" min="0.3" max="3.0" nbins="20"  plot="false"/>')


def file_pot(fn, hist):
    """Integral of the POT histogram `hist` in `fn` (SPINE writes events/<data dir>/POT), via ROOT; None if
    the file or histogram is not there."""
    if not os.path.exists(fn):
        return None
    code = (f'TFile f("{fn}"); auto* h = dynamic_cast<TH1*>(f.Get("{hist}")); '
            f'if (h) printf("POT=%.8g\\n", h->Integral(0, h->GetNbinsX() + 1)); else printf("POT=none\\n");')
    try:
        out = subprocess.run(["root", "-l", "-b", "-q", "-e", code], capture_output=True, text=True, timeout=300).stdout
    except (OSError, subprocess.TimeoutExpired):
        return None
    m = re.search(r"POT=([0-9.eE+-]+)\b", out)
    return m.group(1) if m and float(m.group(1)) > 0 else None


def prefix_of(fn):
    return re.sub(r"_(cvrw|cvmc|dirt|data)\.root$", "", os.path.basename(fn))


def variables(branch):
    """The branch's variables in index order (<variable> and <variable2D>)."""
    return [m.group(2).strip() for m in re.finditer(r"<(variable2D|variable)>(.*?)</\1>", branch, re.S)]


def subchannel_lines(ch):
    return re.findall(r"<subchannel\b[^>]*/>", ch)


def channel_block(name, unit, subs):
    return (f'<channel name="{name}" unit="{unit}">\n    BINS\n{TRUE_BINS}\n' +
            "".join(f"    {s}\n" for s in subs) + "</channel>")


def pattern_of(entry):
    """The subchannel pattern a variation applies to (norm: the NAME:fraction form), or None."""
    ap = attr(entry, "apply_to_subchannel")
    if ap is not None:
        return ap
    if attr(entry, "type") == "norm":
        m = re.search(r">([^<]*)</allowlist>", entry)
        name = (m.group(1) if m else attr(entry, "name") or "").strip()
        return name.rsplit(":", 1)[0] if ":" in name else None
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--spine-xml", default="/flare/neutrinoGPU/SBN_PROfit/debug/joint/spine_icarus_combined.xml")
    ap.add_argument("--out", default="/flare/neutrinoGPU/SBN_PROfit/datamc_spine_templates")
    ap.add_argument("--systematics", default="weights", choices=["weights", "none"])
    ap.add_argument("--spine-data-tree", default="selected", help="tree inside SPINE's data directories")
    ap.add_argument("--pot", action="append", default=[], metavar="RUN=POT",
                    help="detector (= data) POT for a run, e.g. sbnd_run1=4.5e18; overrides the data file's own POT")
    ap.add_argument("--fallback-pot", action="append", default=[], metavar="RUN=POT",
                    help="POT to use if the run's data file has no POT histogram (the driver passes the Gumple "
                         "data template's)")
    ap.add_argument("--pot-hist", default="POT", help="name of the POT histogram in the data directory (default POT)")
    a = ap.parse_args()
    pots = dict(p.split("=", 1) for p in a.pot)
    fallback = dict(p.split("=", 1) for p in a.fallback_pot)
    S = live(open(a.spine_xml).read())

    model = re.search(r"<model\b.*?</model>", S, re.S)
    if not model:
        sys.exit(f"ERROR: no <model> in {a.spine_xml}")
    det_pot = {attr(d, "name"): attr(d, "pot") for d in re.findall(r"<detector\b[^>]*>", S)}
    channels = [(attr(c.split(">", 1)[0], "name"), attr(c.split(">", 1)[0], "unit") or "", subchannel_lines(c))
                for c in re.findall(r"<channel\b.*?</channel>", S, re.S)]
    vl = re.search(r"<variation_list\b.*?</variation_list>", S, re.S)
    allow = re.findall(r"<allowlist\b[^>]*?(?:/>|>[^<]*</allowlist>)", vl.group(0)) if vl else []
    corrs = [c.split() for c in re.findall(r"<correlation>(.*?)</correlation>", S)]

    groups = {}
    for mc in re.findall(r"<MCFile\b.*?</MCFile>", S, re.S):
        groups.setdefault(prefix_of(attr(mc.split(">", 1)[0], "filename")), []).append(mc)
    written = []
    for run, mcs in sorted(groups.items()):
        dets = {s.split("_")[1] for mc in mcs for s in re.findall(r'associated_subchannel\s*=\s*"([^"]+)"', mc)}
        if len(dets) != 1:
            sys.exit(f"ERROR: {run}: subchannels name {len(dets)} detectors ({sorted(dets)}), expected one")
        det = dets.pop()
        offbeam = next((mc for mc in mcs if any(attr(mc.split(">", 1)[0], "treename").startswith(o) for o in SPINE_DATA_DIRS)), None)
        if offbeam is None:
            sys.exit(f"ERROR: {run}: no offbeam MCFile to take the data cuts from")
        oh = offbeam.split(">", 1)[0]
        otree, ofile = attr(oh, "treename"), attr(oh, "filename")
        ddir = next(d for o, d in SPINE_DATA_DIRS.items() if otree.startswith(o))
        dfile = os.path.join(os.path.dirname(ofile), run + "_data.root")
        if not os.path.exists(dfile):
            print(f"WARNING: {dfile} does not exist (yet)", file=sys.stderr)
        # the detector POT = the data's exposure: --pot, else the data file's own POT histogram, else the
        # fallback (Gumple's data template), else the XML's (an analysis target: absolute plots would be off)
        hist = f"{ddir}{a.pot_hist}"
        if run in pots:
            pot, src = pots[run], "--pot"
        elif (fp := file_pot(dfile, hist)) is not None:
            pot, src = fp, f"{os.path.basename(dfile)}:{hist}"
        elif run in fallback:
            pot, src = fallback[run], "fallback (no POT histogram in the data file)"
        elif det_pot.get(det):
            pot, src = det_pot[det], "the XML's detector POT (NOT the data POT: absolute plots will be off)"
            print(f"WARNING: {run}: no data POT found; using {src}", file=sys.stderr)
        else:
            sys.exit(f"ERROR: {run}: no data POT found; pass --pot {run}=<POT>")
        print(f"  {run}: data POT {pot} from {src}")

        # ---- MC template
        mc_out = []
        for mc in mcs:
            hdr = mc.split(">", 1)[0]
            hdr = re.sub(r'scale\s*=\s*"[^"]*"', 'scale="1.0"', hdr) if attr(hdr, "scale") else hdr
            friends = "".join(f'\n    <friend treename="{f}" />' for f in dict.fromkeys(re.findall(r'<friend treename="([^"]+)"', mc)))
            brs = []
            for b in re.findall(r"<branch\b.*?</branch>", mc, re.S):
                # the opening tag: up to the '>' before the first variable (cut strings may contain '>')
                bh = re.match(r"(<branch\b.*?)>\s*<(?:variable|variable2D)>", b, re.S).group(1)
                v = variables(b)
                le, te = (v[1], v[2]) if len(v) >= 3 else ("0.0", "0.0")
                brs.append(f"    {bh}>\n        <variable>BRANCH</variable>\n        <variable>{le}</variable>\n"
                           f"        <variable>{te}</variable>\n    </branch>")
            mc_out.append(f"{hdr}>{friends}\n" + "\n".join(brs) + "\n</MCFile>")
        subs_full = {f"nu_{det}_{c}_{attr(s, 'name')}" for c, _, ss in channels for s in ss}
        kept = []
        if a.systematics == "weights":
            for e in allow:
                t = attr(e, "type")
                if t in ("hist1d", "hist2d"):
                    continue
                pat = pattern_of(e)
                if pat is not None and not any(re.search(pat, s) for s in subs_full):
                    continue                                    # nothing of this run: PROfit would stop
                kept.append(e)
        names = set()
        for e in kept:
            m = re.search(r">([^<]*)</allowlist>", e)
            names.add((m.group(1) if m else attr(e, "name") or "").strip())
        kc = [c for c in corrs if len(c) == 3 and c[0] in names and c[1] in names]
        head = (f'<?xml version="1.0" ?>\n<!-- SPINE Data/MC template ({run}), generated by make_spine_datamc_templates.py '
                f'from {os.path.basename(a.spine_xml)}: BRANCH / BINS to fill; scale 1; systematics: {a.systematics} '
                f'(no histogram detector systematics) -->\n<mode name="nu" />\n<detector name="{det}" pot="{pot}"/>\n')
        mc_xml = (head + "\n".join(channel_block(n, u, ss) for n, u, ss in channels) + "\n" + model.group(0) + "\n\n" +
                  "\n\n".join(mc_out) + "\n\n<variation_list>\n" + "".join(f"    {e}\n" for e in kept) + "</variation_list>\n" +
                  "".join(f"<correlation>{' '.join(c)}</correlation>\n" for c in kc))

        # ---- data template
        dbrs = []
        for b in re.findall(r"<branch\b.*?</branch>", offbeam, re.S):
            sub = re.sub(r"_intime$", "_data", attr(b, "associated_subchannel"))
            dbrs.append(f'    <branch associated_subchannel = "{sub}" incl_systematics = "false" model_rule = "0" '
                        f'additional_weight = "{reco_only(attr(b, "additional_weight") or "1")}" >\n'
                        f"        <variable>BRANCH</variable>\n        <variable>0.0</variable>\n        <variable>0.0</variable>\n    </branch>")
        data_subs = ['<subchannel name="data" plotname="Data" color="#000000"/>']
        data_xml = (head + "\n".join(channel_block(n, u, data_subs) for n, u, _ in channels) + "\n\n" +
                    # pot = the detector POT, as in the Gumple data templates: data enters unscaled. Without
                    # pot=, PROfit assumes pot=1 and weights every data event by the full detector POT.
                    f'<MCFile treename="{ddir}{a.spine_data_tree}" filename="{dfile}" scale="1" pot="{pot}">\n' + "\n".join(dbrs) + "\n</MCFile>\n")

        d = os.path.join(a.out, run)
        os.makedirs(d, exist_ok=True)
        for name, text in ((f"spine_bash_rwt_{run}.xml", mc_xml), (f"spine_data_bash_{run}.xml", data_xml)):
            open(os.path.join(d, name), "w").write(text)
        written.append((run, det, pot, len(mcs), len(kept), len(allow), len(kc)))
    for run, det, pot, n, k, nall, ncor in written:
        print(f"  {a.out}/{run}/: detector {det} (pot {pot}), {n} MCFiles; {k} of {nall} systematics, {ncor} correlations")


if __name__ == "__main__":
    main()
