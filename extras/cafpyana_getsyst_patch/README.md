# cafpyana getsyst.py knob-order fix (reference only)

cafpyana's `makedf/getsyst.py` once labelled the universes of +/- sigma weight sets by position
(universe 0 = +1 sigma, 1 = -1 sigma, ...), while the SBN_v1 producers store them as
[-1, +1, -2, +2, -3, +3]. This fix read the stored knob values from the CAF instead
(`knobvals.py` decodes the memberwise-streamed `wgts.map` branch without ROOT).

The issue has since been fixed in cafpyana itself; this directory is kept only as a record. The
patch applies to cafpyana N8Dev as of when it was written.
