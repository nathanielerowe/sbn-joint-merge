# sbn-joint-merge

Tools to combine the **Gumple** and **SPINE** SBN analyses in PROfit: match the events both analyses
select, share the systematics they have in common, build the combined fit XMLs, and make Data/MC
comparisons of the sidebands only one analysis selects.

Requirements: Python 3 (standard library + numpy) and the C++ ROOT that PROfit uses (`root-config` on
`PATH`). The merge compiles its ROOT helper (`merge/ovl_tool.cxx`) on first use. No uproot is needed,
except by two optional checks.

![merge overview](docs/merge_overview.png)

## Layout

| directory | contents |
|---|---|
| `merge/` | the merge (`make_overlap_friends.py` + `ovl_tool.cxx`), the combined XMLs (`build_combined.py`), and `merge_config.json` with everything production-specific |
| `datamc/` | the Data/MC sideband pipeline (Gumple-only and SPINE-only), its plotting loop and helpers; uses `merge/` |
| `checks/` | diagnostics: pre-flight checks of combined XMLs, systematics and knob comparisons |
| `extras/cafpyana_getsyst_patch/` | a reference fix of cafpyana's `getsyst.py` knob labelling; superseded by the fix made in cafpyana itself |
| `docs/` | the overview diagram |

The scripts in `datamc/` and `checks/` find the merge scripts in their own directory, in `../merge`
(this layout) or in `..`, whichever has them first; `--merge-dir` overrides.

## 1. Combined fit

```
# 1. match the analyses; write overlap flags (<tree>_ovl), shared-knob copies (<weight tree>_sbn) and
#    SPINE's fake-data trees into copies of the inputs; record everything in the manifest
python3 merge/make_overlap_friends.py --gumple GumpleANLNov17.xml --spine spine_icarus_combined.xml \
    --gumple-out-base /flare/neutrinoGPU/SBN_PROfit/merged_v7/gumple \
    --spine-out-base  /flare/neutrinoGPU/SBN_PROfit/merged_v7/spine \
    --manifest merge_manifest_v7.json --log merge_v7.log -j 24          # --resume reuses existing copies

# 2. the three combined XMLs: _gumplemain, _spinemain (overlap counted once by that analysis) and
#    _correlated (overlap in both, correlated statistics)
python3 merge/build_combined.py --manifest merge_manifest_v7.json -o combined_gumple_spine_v7.xml \
    --config merge/merge_config.json

# 3. before a long fit: will PROfit find every systematic in every file?
python3 checks/check_combined_xml.py combined_gumple_spine_v7_correlated.xml -j 16
```

- **Matching:** within a trigger (run, event), selected entries are paired by reconstructed-vertex
  distance, nearest first and one-to-one, within `--vtx-tol` (5 cm).
- **Systematics:** a knob in both XMLs is *shared* if matched events carry identical weights on the common
  knob points (splines) or universes (covariances); both analyses then read `shared_<knob>`. Otherwise
  it is *split*, with a configured cross-analysis correlation. One-point dials are shared through an
  implicit CV at 0 when Gumple's weight there is exactly 1 (`--no-implicit-cv` turns that off).
- **`merge_config.json`:** sample maps, channel bits, branch names, file patterns, and for
  `build_combined.py` the extra binnings, subchannel patterns, cross-analysis correlations (including
  the POT toroid block derived from Gumple's correlation model), correlation overrides and
  `no_systematics_samples`. The merge stores the config in its manifest; `build_combined.py --config`
  changes XML-level settings without a new merge.

## 2. Data/MC sidebands

Data/MC comparisons of the events only one analysis selects. The DataMC merge runs on exactly the files
the Data/MC templates read, MC and on-beam data, so every entry gets its overlap flag.

```
REPO=/path/to/sbn-joint-merge
SB=/flare/neutrinoGPU/SBN_PROfit/sBruce/Nov17/sbn-rewgted-28     # rendered DataMC templates + sBruce files
mkdir -p /flare/neutrinoGPU/SBN_PROfit/datamc_work && cd /flare/neutrinoGPU/SBN_PROfit/datamc_work

# Gumple-only, and SPINE-only from templates generated from the SPINE analysis XML
bash $REPO/datamc/run_datamc_sidebands.sh --templates $SB --sbruce-dir $SB --spine-sideband
#   (--resume on reruns reuses the copies; -h lists all options)

# plots (PROfit; -h lists variables, binnings, modes); output in ./sideband_plots
bash $REPO/datamc/plot_datamc_sidebands.sh --side gumple --mode both -j 8 --threads 8
bash $REPO/datamc/plot_datamc_sidebands.sh --side spine  --mode both -j 8 --threads 8

# all PDFs of a directory in one file
bash $REPO/datamc/combine_pdfs.sh sideband_plots
```

| file | role |
|---|---|
| `run_datamc_sidebands.sh` | the driver: merge inputs, the merge (`--write gumple`, or `both` with a SPINE side), the sideband templates |
| `make_datamc_merge_inputs.py` | merge inputs from the Gumple DataMC templates and the SPINE XML, incl. SPINE's on-beam data |
| `make_spine_datamc_templates.py` | SPINE Data/MC templates per run, generated from the SPINE analysis XML |
| `make_sideband_templates.py` | sideband versions of templates: merged files, `<tree>_ovl` friend, veto on every branch |
| `plot_datamc_sidebands.sh` | the plotting loop around PROfit (each variable processed once, both modes from PROfit's cache) |
| `data_coverage.C` | do the two data samples cover the same runs? estimates SPINE's data POT from Gumple's |
| `find_pot.C` | finds the POT stored in a file (SPINE's data files: `events/<data dir>/POT`) |
| `combine_pdfs.sh` | merges the plot PDFs of a directory (pypdf, qpdf, pdfunite, gs or pdftk) |

- **Vetoes:** Gumple-only is `weight_2="(ovl_spine == 0) * (ovl_gump != 0)"`, SPINE-only is
  `"(ovl_gump == 0) * (ovl_spine != 0)"`. The second factor keeps only entries the merge actually
  tested, so templates with looser cuts than the merge's selection cannot count untested entries as
  non-overlapping.
- **Detector systematics** of the sidebands are the full-selection responses (Gumple DetVar with
  `include_only_weights="1"`; SPINE histogram ratios), applied to the sideband events. The generated
  SPINE templates leave SPINE's histogram detector systematics out: they are binned in the analysis
  variable and would be wrong for other plotted variables.
- **POT:** each generated SPINE template's detector POT is SPINE's own data exposure, read from its data
  file (`--spine-pot` overrides; the Gumple data template's POT is only a fallback). The data enters
  unscaled and the MC is scaled to it.
- **Assumption:** SPINE's on-beam data and Gumple's cover the same runs. `data_coverage.C` checks it;
  data events from runs only one sample contains would look non-overlapping.

## 3. Checks

| file | question |
|---|---|
| `check_combined_xml.py` | does every MCFile carry every systematic PROfit will require (PROfit's own rule)? |
| `compare_systematics.py` | which systematics only one analysis has; which common ones vary different samples |
| `compare_knob.C` | does a knob agree between the analyses on matched events? |
| `knob_sign.C` | which way does a knob's +1 point move the nu / nubar weights? |
| `caf_knobs.C` | the stored knob value of every universe in a CAF (no CAF libraries needed) |
| `check_caf_knobs.py` | the same from the event weights, inferring the order where the stored values are unreadable (needs uproot) |
| `check_ovl.C` | how much a wrong `_ovl` friend changed a result |
| `tree_usage.py` | how much of the merge's copied data PROfit actually reads (needs uproot) |

## Generated files

The tools write merged copies, manifests, logs, compiled helpers (`ovl_tool_<hash>`), PROfit caches
(`*_prop.bin`, ...) and filled temporary XMLs; `.gitignore` keeps them out of the repository. Run them
from a work directory, not inside the repository.
