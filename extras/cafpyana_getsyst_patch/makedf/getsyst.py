import re
import warnings

import uproot
import numpy as np
import pandas as pd
import awkward as ak

try:                                          # package import (makedf.getsyst) or flat import (getsyst)
    from .knobvals import knob_values, KnobValueError
except ImportError:
    from knobvals import knob_values, KnobValueError

# Knob order of +/- sigma weight sets, used ONLY if the stored knob values cannot be read: (name
# pattern, order); a pattern applies only if the set has exactly len(order) universes. Checked
# against a SBND2026A CAF (SBND2026A_AR23plus_knobs_BNBLight_CV_v1_00_01). Sets matching nothing
# (other producers, other grids such as PionAbsWeighter's ascending [-3..3]) raise an error.
_FALLBACK_ORDER = [(r"^ZExpPCAWeighter_SBN_v3_", [1, -1, 2, -2, 3, -3, 0]),
                   (r"_SBN_v3_", [1, -1, 2, -2, 3, -3]),
                   (r"_SBN_v1_", [-1, 1, -2, 2, -3, 3])]


def _sigma_layout(s, vals, nwgt):
    """[(k, index of +k, index of -k)] and the index of 0 (or None) for a +/- sigma weight set with
    stored knob values `vals`. Raises ValueError if the grid is not +/-1..+/-K (optionally with 0)."""
    v = [round(float(x), 4) for x in vals]
    if len(v) != nwgt:
        raise ValueError(f"{s}: {len(v)} stored knob values for {nwgt} universes")
    nz = [x for x in v if x != 0]
    K = len(nz) // 2
    if (len(nz) % 2 or len(set(v)) != len(v) or v.count(0) > 1
            or sorted(nz) != [float(k) for k in range(-K, 0)] + [float(k) for k in range(1, K + 1)]):
        raise ValueError(f"{s}: knob values {vals} are not a +/- sigma grid; getsyst cannot label them "
                         f"as ps<n>/ms<n> (read the universes directly instead)")
    pairs = [(k, v.index(float(k)), v.index(float(-k))) for k in range(1, K + 1)]
    return pairs, (v.index(0.0) if 0.0 in v else None)


def _fallback_vals(s, nwgt):
    for rx, order in _FALLBACK_ORDER:
        if re.search(rx, s) and len(order) == nwgt:
            return order
    raise ValueError(f"{s}: stored knob values unreadable and no known knob order for this producer; "
                     f"refusing to guess (pass knob_order='positional' for the old behaviour)")


def getsyst(f, systematics, nuind, multisim_nuniv=100, slim=False, slimname="slim", knob_order="stored"):
    """knob_order: "stored" (default) labels the universes of +/- sigma weight sets from the knob
    values stored in the CAF (globalTree wgts[i].map[j].vals), falling back to the known producer
    conventions if those cannot be read; "positional" is the old rule (universe 0 = ps1, 1 = ms1, ...,
    0 sigma last if the count is odd), kept for comparisons."""
    if "globalTree" not in f:
        return pd.DataFrame(index=nuind.index)
    if knob_order not in ("stored", "positional"):
        raise ValueError(f"knob_order must be 'stored' or 'positional', not {knob_order!r}")
    knobs = None
    if knob_order == "stored":
        try:
            knobs = knob_values(f)
        except KnobValueError as e:
            warnings.warn(f"getsyst: cannot read the stored knob values ({e}); using the known producer conventions")

    nuidx = pd.MultiIndex.from_arrays([nuind.index.get_level_values(0), nuind])

    if slim:
        # one column to save them all
        cols = pd.MultiIndex.from_product(
            [[slimname], [f"univ_{i}" for i in range(multisim_nuniv)]],
        )
        systs_slim = pd.DataFrame(
            1.0,
            index=nuidx,
            columns=cols,
        )

    globalTree = f["globalTree"]
    wgt_names = [n for n in f["globalTree"]['global/wgts/wgts.name'].arrays(library="np")['wgts.name'][0]]
    wgt_types = f["globalTree"]['global/wgts/wgts.type'].arrays(library="np")['wgts.type'][0]
    wgt_nuniv = f["globalTree"]['global/wgts/wgts.nuniv'].arrays(library="np")['wgts.nuniv'][0]

    isyst = pd.Series(np.repeat(list(range(len(wgt_nuniv))), wgt_nuniv), name="isyst")
    isyst.index.name = "iwgt"
    nuniv = wgt_nuniv.sum()

    wgts = ak.to_dataframe(f["recTree"]['rec.mc.nu.wgt.univ'].arrays(library="ak"), how=None)[0].astype(np.float32)
    wgts["inu"] = wgts.index.get_level_values(1) // nuniv
    wgts["iwgt"] = wgts.index.get_level_values(1) % nuniv
    wgts = wgts.reset_index().set_index(["entry", "inu", "iwgt"]).drop(columns="subentry")
    wgts.columns = ["wgt"]
    wgts = wgts.join(isyst)

    systs = []
    for s in systematics:
        isyst = wgt_names.index(s)
        this_systs = []

        # Get weight type
        # +/- 1,2,3 sigma
        if wgt_types[isyst] == 3 and wgt_nuniv[isyst] == 1: # morph unisim
            s_morph = wgts[wgts.isyst == isyst].wgt.groupby(level=[0,1]).first()
            s_morph.name = (s, "morph")

            if slim:
                for i in range(multisim_nuniv):
                    seed_input = s + str(i) + str(id(f))
                    np.random.seed(hash(seed_input) % (2**32))
                    wgt = 1 + (s_morph - 1) * 2 * np.abs(np.random.normal(0, 1)) # std -> unc.
                    wgt = np.maximum(wgt, 0)
                    systs_slim[(slimname, f"univ_{i}")] = systs_slim[(slimname, f"univ_{i}")].values * wgt

            else:
                this_systs.append(s_morph)

        elif wgt_types[isyst] == 3 and wgt_nuniv[isyst] > 1: # +/- sigma unisim
            nwgt = wgts[wgts.isyst == isyst].wgt.groupby(level=[0,1]).size().values[0]
            if knob_order == "positional":           # old rule: ps1, ms1, ps2, ms2, ..., [cv]
                pairs = [(k + 1, 2 * k, 2 * k + 1) for k in range(nwgt // 2)]
                icv = nwgt - 1 if nwgt % 2 != 0 else None
            else:
                stored = knobs.get(s) if knobs is not None else None
                if stored is not None and len(stored) != 1:
                    raise ValueError(f"{s}: {len(stored)} parameters in one +/- sigma weight set")
                vals = stored[0][1] if stored else _fallback_vals(s, nwgt)
                pairs, icv = _sigma_layout(s, vals, nwgt)
            for k, ip, im in pairs:
                s_ps = wgts[wgts.isyst == isyst].wgt.groupby(level=[0,1]).nth(ip)
                s_ps.name = (s, "ps%i" % k)
                s_ms = wgts[wgts.isyst == isyst].wgt.groupby(level=[0,1]).nth(im)
                s_ms.name = (s, "ms%i" % k)

                if slim and k == 1: # use ps1
                    for i in range(multisim_nuniv):
                        seed_input = s + str(i) + str(id(f))
                        np.random.seed(hash(seed_input) % (2**32))
                        wgt = 1 + (s_ps - 1) * np.random.normal(0, 1)
                        wgt = wgt.reset_index(level=2, drop=True)  # Drop the 'iwgt' level to match systs_slim index
                        wgt = np.maximum(wgt, 0)
                        systs_slim[(slimname, f"univ_{i}")] = systs_slim[(slimname, f"univ_{i}")].values * wgt
    
                else:
                    this_systs.append(s_ps.droplevel(2))
                    this_systs.append(s_ms.droplevel(2))

            # the 0-sigma weight, if the set has one (where the stored knob values say it is)
            if icv is not None:
                s_cv = wgts[wgts.isyst == isyst].wgt.groupby(level=[0,1]).nth(icv)
                s_cv.name = (s, "cv")
                this_systs.append(s_cv.droplevel(2))
            # otherwise, assume it's one
            elif this_systs:
                this_systs.append(pd.Series(1, index=this_systs[-1].index, name=(s, "cv")))

        elif wgt_types[isyst] == 0: # multisim
            this_wgts = wgts[wgts.isyst == isyst].wgt.groupby(level=[0,1]).head(multisim_nuniv) # limit to 250 universes
            this_wgts = this_wgts.reset_index(level=2)
            this_wgts = this_wgts.pivot_table(values="wgt", index=["entry", "inu"], columns="iwgt")
            this_wgts.columns = pd.MultiIndex.from_tuples([(s, "univ_%i"% i) for i in range(len(this_wgts.columns))])

            if slim:
                for i in range(multisim_nuniv):
                    systs_slim[(slimname, f"univ_{i}")] = systs_slim[(slimname, f"univ_{i}")].values * this_wgts[(s, f"univ_{i}")]

            for c in this_wgts.columns:
                this_systs.append(this_wgts[c])

        else:
            raise Exception("Cannot decode systematic uncertainty: %s" % s)

        for syst in this_systs:
            systs.append(syst)

    # Downcast weights to float32: they are ~O(1) reweighting factors and the
    # analysis loaders read them as float32 anyway. pivot_table / reindex above
    # silently upcast the float32 raw weights (line 32) back to float64, so cast
    # once here -- this also halves the peak RAM of the ~1 GB/split wgt table.
    if slim:
        s_idx = systs_slim.index.get_indexer(nuidx)
        systs_slim.loc[s_idx < 0, :] = 1.
        systs_slim.index = nuind.index
        return systs_slim.astype(np.float32)

    else:
        systs = pd.DataFrame(systs).T
        s_idx = systs.index.get_indexer(nuidx)
        systs_match = systs.iloc[s_idx]
        systs_match.loc[s_idx < 0, :] = 1.
        systs_match.index = nuind.index
        return systs_match.astype(np.float32)

