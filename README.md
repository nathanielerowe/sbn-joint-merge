# sbn-joint-merge

Tools to combine the **Gumple** and **SPINE** SBN analyses in PROfit: match the events both analyses
select, share the systematics they have in common, build the combined fit XMLs, and make Data/MC
comparisons of the sidebands only one analysis selects.

Requirements: Python 3 (standard library + numpy) and the C++ ROOT that PROfit uses (`root-config` on
`PATH`). The merge compiles its ROOT helper (`merge/ovl_tool.cxx`) on first use. No uproot is needed.

![merge overview](merge_overview.png)

## Layout

| file | contents |
|---|---|
| `merge/make_overlap_friends.py` | **the merge** (run this): options, selections, vertex matching, SPINE's reBruce trees, the write pass |
| `merge/systematics.py` | the systematics both analyses use: weight agreement on matched events, shared or split |
| `merge/rootio.py` | `ovl_tool` (compiles and runs it) and the parallel copies of the input files |
| `merge/common.py` | configuration, run-time state, logging, XML helpers |
| `merge/ovl_tool.cxx` | the C++ ROOT helper: all ROOT I/O of the merge (its header lists the commands) |
| `merge/build_combined.py` | **the combined XMLs** from a merge's manifest |
| `merge/merge_config.json` | everything production-specific (each setting is described in the file) |
| `datamc/run_datamc_sidebands.sh` | **the Data/MC sideband pipeline** (Gumple-only and SPINE-only); the other `datamc/` scripts are its steps |
| `datamc/plot_datamc_sidebands.sh` | **the Data/MC plots** of the sideband templates (PROfit) |
| `merge_overview.png` | the overview diagram |

The scripts in `datamc/` find the merge in their own directory, in `../merge` (this layout) or in `..`,
whichever has it first; `--merge-dir` overrides.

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
mkdir -p /flare/neutrinoGPU/SBN_PROfit/datamc_work && cd /flare/neutrinoGPU/SBN_PROfit/datamc_work

# Gumple-only and full Gumple from the templates in datamc/templates/ (ANL paths); SPINE-only and
# full SPINE from templates generated from the SPINE analysis XML
bash $REPO/datamc/run_datamc_sidebands.sh --spine-sideband
#   (--resume on reruns reuses the copies; -h lists all options)

# plots (PROfit; -h lists variables, binnings, modes); output in ./sideband_plots
bash $REPO/datamc/plot_datamc_sidebands.sh --side gumple --sample sideband --mode both -j 8 --threads 8
bash $REPO/datamc/plot_datamc_sidebands.sh --side gumple --sample all      --mode both -j 8 --threads 8
bash $REPO/datamc/plot_datamc_sidebands.sh --side spine  --sample sideband --mode both -j 8 --threads 8
bash $REPO/datamc/plot_datamc_sidebands.sh --side spine  --sample all      --mode both -j 8 --threads 8
```

| file | role |
|---|---|
| `run_datamc_sidebands.sh` | the driver: merge inputs, the merge (`--write gumple`, or `both` with a SPINE side), the sideband templates |
| `make_datamc_merge_inputs.py` | merge inputs from the Gumple DataMC templates and the SPINE XML, incl. SPINE's on-beam data |
| `make_spine_datamc_templates.py` | SPINE Data/MC templates per run, generated from the SPINE analysis XML |
| `make_sideband_templates.py` | sideband versions of templates: merged files, `<tree>_ovl` friend, veto on every branch; `--no-veto`: the full selection |
| `plot_datamc_sidebands.sh` | the plotting loop around PROfit (each variable processed once, both modes from PROfit's cache) |
| `templates/` | the Gumple DataMC templates (GUMP, MAPLEMP; SBND, ICARUS Run 2 and 4) with ANL paths: see `templates/README.md` |

- **Vetoes:** Gumple-only is `weight_2="(ovl_spine == 0) * (ovl_gump != 0)"`, SPINE-only is
  `"(ovl_gump == 0) * (ovl_spine != 0)"`. The second factor keeps only entries the merge actually
  tested, so templates with looser cuts than the merge's selection cannot count untested entries as
  non-overlapping.
- **Detector systematics** are kept, as in the combined-fit XMLs: the responses come from each
  analysis's full selection, so for the sidebands (whose events are not a random subset of the selection)
  they are an approximation, the same one `_gumplemain` / `_spinemain` make for the vetoed analysis. They
  only hold in variables the responses exist for: Gumple's DetVar samples work for any variable, SPINE's
  histograms only for their own. `--no-detsys` removes them.
- **POT:** each generated SPINE template's detector POT is SPINE's own data exposure, read from its data
  file (`--spine-pot` overrides). The data enters unscaled and the MC is scaled to it.
- **Blinding:** the ICARUS normalisation is blinded by default: `plot_datamc_sidebands.sh` makes only
  `--shapeonly` plots for `icarus2` / `icarus4` (prediction scaled to the data's integral, shape-only
  systematics and chi2), never keeps their data caches, and removes their logs on success, since
  PROfit logs data counts. `--unblind-norm "icarus2 icarus4"` lifts it, once that is allowed.
- **Assumption:** SPINE's on-beam data and Gumple's cover the same runs; data events from runs only one
  sample contains would look non-overlapping.

## Generated files

The tools write merged copies, manifests, logs, compiled helpers (`ovl_tool_<hash>`), PROfit caches
(`*_prop.bin`, ...) and filled temporary XMLs; `.gitignore` keeps them out of the repository. Run them
from a work directory, not inside the repository.
