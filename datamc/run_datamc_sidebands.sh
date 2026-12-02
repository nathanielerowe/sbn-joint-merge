#!/bin/bash
### Non-overlapping sidebands for the Data/MC comparisons (GUMP and MAPLEMP; SBND, ICARUS Run 2, Run 4).
###  1. make_datamc_merge_inputs.py : merge inputs from the rendered DataMC templates + SPINE's XML (+ its data)
###  2. make_overlap_friends.py     : the matching. Gumple only: --write gumple (SPINE's files read, not copied);
###                                   with --spine-templates: --write both
###  3. make_sideband_templates.py  : Gumple-only templates, same names, for test_datamc.sh
###  4. (--spine-templates)          : SPINE-only templates, same names
### Run with -h for the options.
set -euo pipefail
HERE=$(dirname "$(readlink -f "$0")")
BASE=/flare/neutrinoGPU/SBN_PROfit

### ---- defaults (override with the options below)
TEMPLATES_DIR=""                                   # required
SBRUCE_DIR=""                                      # required
FERMILAB_PREFIX=/exp/sbnd/data/users/nrowe/sbn-rewgted-28
SPINE_XML=$BASE/debug/joint/spine_icarus_combined.xml
SPINE_DATA_TREE=selected
MERGE_DIR=""                                       # default: this directory, ../merge or .., whichever has the merge
CONFIG=""                                          # default: <merge-dir>/merge_config.json
MERGED=$BASE/merged_datamc
OUT_GUMPLE=$BASE/datamc_gumple_only
SPINE_TEMPLATES_DIR=""
SPINE_GEN=0
SPINE_POTS=()
SPINE_SYST=weights
SPINE_WORK=/flare/neutrinoGPU/nupur/spineosc_analysis/work
SPINE_EXTRA_MAPS=()
SPINE_EXTRA_TREES=()
OUT_SPINE=$BASE/datamc_spine_only
SELECTIONS="GUMP MAPLEMP"
JOBS=24
EXTRA_MAPS=()
MERGE_ARGS=()

usage() {
cat <<EOF
Usage: $(basename "$0") --templates DIR --sbruce-dir DIR [options] [-- extra merge options]

Required:
  --templates DIR        rendered DataMC templates on Aurora (rend_it_all.sh output): DIR/<SEL>/*bash*_<SEL>.xml,
                         i.e. {sbnd,icarus2,icarus4}_bash_rwt_<SEL>.xml and the *data*_bash_<SEL>.xml files
  --sbruce-dir DIR       Aurora copy of $FERMILAB_PREFIX
                         (holds GUMP/, MAPLEMP/ with the *_sbruce.root files the templates read)
Options (default):
  --fermilab-prefix P    the templates' file prefix to replace by --sbruce-dir ($FERMILAB_PREFIX)
  --path-map OLD=NEW     an additional path rewrite; repeatable
  --spine-xml FILE       SPINE's analysis XML ($SPINE_XML)
  --spine-data-tree NAME tree inside SPINE's events/*bnblight*/ data directories ($SPINE_DATA_TREE)
  --merge-dir DIR        make_overlap_friends.py, ovl_tool.cxx, merge_config.json
                         (default: this script's directory, ../merge or .., the first that has them)
  --config FILE          merge config (<merge-dir>/merge_config.json)
  --merged DIR           merged copies ($MERGED)
  --out-gumple DIR       Gumple-only templates; give this to test_datamc.sh ($OUT_GUMPLE)
  --spine-sideband       SPINE-only sideband from templates GENERATED from --spine-xml (the XML the merge
                         takes SPINE's selection from): per run, like the Gumple ones, in DIR/templates/ of
                         --out-spine; their SPINE-only versions in --out-spine/SPINE/<run>/
  --spine-systematics S  systematics in the generated SPINE templates: weights (flux/xsec/norm/MC stat,
                         default) or none (CV only: much faster plots, no error band)
  --spine-pot RUN=POT    detector (= data) POT of a generated SPINE run template, e.g. sbnd_run1=4.5e18;
                         default: SPINE's own data file (the POT histogram in its data directory); only if
                         that has none, the POT of the matching Gumple data template
  --spine-templates DIR  instead: external SPINE DataMC templates: DIR/*.xml and DIR/*/*.xml (e.g. detector_data_access/ with
                         sbnd_run1/, icarus_run2/); adds the SPINE-only sideband (none)
  --spine-work DIR       where the SPINE templates' relative work/ paths point ($SPINE_WORK). Their data
                         (work/<det>_dataaccess.root : events/<...>_bnblight_full/selected) is swapped for the
                         data the merge matched (<det>_data.root : events/<...>bnblight.../selected)
  --spine-path-map O=N   extra path rewrite for the SPINE templates (before the defaults); repeatable
  --spine-tree-map O=N   extra tree swap for the SPINE templates (before the defaults); repeatable
  --out-spine DIR        SPINE-only templates go to DIR/SPINE/ ($OUT_SPINE)
  --selections "S ..."   Gumple selections to process ("$SELECTIONS")
  -j, --jobs N           parallel ovl_tool jobs ($JOBS)
  --resume               reuse the copies in --merged (rerun, or add the SPINE side later)
  -h, --help
Everything after -- goes to make_overlap_friends.py, e.g. -- --copy-jobs 8
Intermediate files (merge inputs, manifest, merge_datamc.log) are written to the current directory.
EOF
}

need() { [ $# -ge 2 ] && [ -n "$2" ] || { echo "ERROR: $1 needs a value" >&2; exit 2; }; }
while [ $# -gt 0 ]; do
    case "$1" in
        --templates)       need "$@"; TEMPLATES_DIR=$2; shift 2 ;;
        --sbruce-dir)      need "$@"; SBRUCE_DIR=$2; shift 2 ;;
        --fermilab-prefix) need "$@"; FERMILAB_PREFIX=$2; shift 2 ;;
        --path-map)        need "$@"; EXTRA_MAPS+=(--path-map "$2"); shift 2 ;;
        --spine-xml)       need "$@"; SPINE_XML=$2; shift 2 ;;
        --spine-data-tree) need "$@"; SPINE_DATA_TREE=$2; shift 2 ;;
        --merge-dir)       need "$@"; MERGE_DIR=$2; shift 2 ;;
        --config)          need "$@"; CONFIG=$2; shift 2 ;;
        --merged)          need "$@"; MERGED=$2; shift 2 ;;
        --out-gumple)      need "$@"; OUT_GUMPLE=$2; shift 2 ;;
        --spine-templates) need "$@"; SPINE_TEMPLATES_DIR=$2; shift 2 ;;
        --spine-sideband)  SPINE_GEN=1; shift ;;
        --spine-pot)       need "$@"; SPINE_POTS+=(--pot "$2"); shift 2 ;;
        --spine-systematics) need "$@"; SPINE_SYST=$2; shift 2 ;;
        --out-spine)       need "$@"; OUT_SPINE=$2; shift 2 ;;
        --spine-work)      need "$@"; SPINE_WORK=$2; shift 2 ;;
        --spine-path-map)  need "$@"; SPINE_EXTRA_MAPS+=(--path-map "$2"); shift 2 ;;
        --spine-tree-map)  need "$@"; SPINE_EXTRA_TREES+=(--tree-map "$2"); shift 2 ;;
        --selections)      need "$@"; SELECTIONS=$2; shift 2 ;;
        -j|--jobs)         need "$@"; JOBS=$2; shift 2 ;;
        --resume)          MERGE_ARGS+=(--resume); shift ;;
        -h|--help)         usage; exit 0 ;;
        --)                shift; MERGE_ARGS+=("$@"); break ;;
        *)                 echo "ERROR: unknown option $1 (see -h)" >&2; exit 2 ;;
    esac
done
missing=()
[ -n "$TEMPLATES_DIR" ] || missing+=(--templates)
[ -n "$SBRUCE_DIR" ] || missing+=(--sbruce-dir)
if [ ${#missing[@]} -gt 0 ]; then echo "ERROR: missing ${missing[*]} (see -h)" >&2; exit 2; fi
if [ -z "$MERGE_DIR" ]; then                       # first of: this directory, ../merge, .. that has the merge
    for d in "$HERE" "$HERE/../merge" "$HERE/.."; do
        if [ -f "$d/make_overlap_friends.py" ]; then MERGE_DIR=$(readlink -f "$d"); break; fi
    done
    [ -n "$MERGE_DIR" ] || { echo "ERROR: make_overlap_friends.py not found in $HERE, $HERE/../merge or $HERE/..; pass --merge-dir" >&2; exit 2; }
    echo "merge scripts: $MERGE_DIR"
fi
CONFIG=${CONFIG:-$MERGE_DIR/merge_config.json}
for f in "$SPINE_XML" "$CONFIG" "$MERGE_DIR/make_overlap_friends.py" "$MERGE_DIR/ovl_tool.cxx"; do
    [ -f "$f" ] || { echo "ERROR: $f not found" >&2; exit 2; }
done
if ! python3 "$MERGE_DIR/make_overlap_friends.py" -h 2>/dev/null | grep -q -- "--write"; then
    echo "ERROR: $MERGE_DIR/make_overlap_friends.py is older than this script (no --write option):" >&2
    echo "       replace make_overlap_friends.py, ovl_tool.cxx, build_combined.py and merge_config.json there" >&2
    echo "       with the current ones (merge/ in sbn_merge_tools.tar.gz)" >&2
    exit 2
fi
for d in "$TEMPLATES_DIR" "$SBRUCE_DIR"; do
    [ -d "$d" ] || { echo "ERROR: directory $d not found" >&2; exit 2; }
done
MAPS=(--path-map "$FERMILAB_PREFIX=$SBRUCE_DIR" ${EXTRA_MAPS[@]+"${EXTRA_MAPS[@]}"})

shopt -s nullglob
TEMPLATES=()
### the DataMC templates only (sbnd_bash_rwt_<SEL>.xml, sbnd_data_bash_<SEL>.xml, icarus2_bash_rwt_<SEL>.xml,
### icarus_data2_bash_<SEL>.xml, icarus4_bash_rwt_<SEL>.xml, icarus4_data_bash_<SEL>.xml), not the other
### rendered XMLs that share the directory
for s in $SELECTIONS; do TEMPLATES+=( "$TEMPLATES_DIR/$s"/*bash*_"$s".xml ); done
[ ${#TEMPLATES[@]} -gt 0 ] || { echo "ERROR: no *bash*_<SEL>.xml DataMC templates under $TEMPLATES_DIR/{${SELECTIONS// /,}}/" >&2; exit 2; }
for t in "${TEMPLATES[@]}"; do echo "  template: ${t#$TEMPLATES_DIR/}"; done
echo "${#TEMPLATES[@]} Gumple templates ($SELECTIONS)"
WRITE=gumple
SPINE_TEMPLATES=()
if [ "$SPINE_GEN" = 1 ]; then
    [ -z "$SPINE_TEMPLATES_DIR" ] || { echo "ERROR: --spine-sideband and --spine-templates exclude each other" >&2; exit 2; }
    SPINE_TEMPLATES_DIR=$OUT_SPINE/templates
    ### fallback data POT per run from the Gumple data templates, used only where SPINE's data file has no
    ### POT histogram (the generator reads that first); --spine-pot overrides both
    sel1=${SELECTIONS%% *}
    for pair in sbnd_run1:sbnd_data_bash icarus_run2:icarus_data2_bash icarus_run4:icarus4_data_bash; do
        run=${pair%%:*}; f="$TEMPLATES_DIR/$sel1/${pair#*:}_$sel1.xml"
        case " ${SPINE_POTS[*]-} " in *" $run="*) continue ;; esac
        if [ ! -f "$f" ]; then
            continue
        fi
        ### the live <detector pot=...> of the Gumple data template (comments of any length removed)
        pot=$(python3 -c 'import re, sys
x = re.sub(r"<!--.*?-->", "", open(sys.argv[1]).read(), flags=re.S)
m = re.findall(r"<detector\b[^>]*?\bpot\s*=\s*\"([^\"]+)\"", x)
print(m[0] if len(m) == 1 else "")' "$f")
        if [ -z "$pot" ]; then
            echo "ERROR: cannot read one data POT from $f (no or several <detector pot=...>); pass --spine-pot $run=<POT>" >&2; exit 2
        fi
        SPINE_POTS+=(--fallback-pot "$run=$pot")
    done
    python3 "$HERE/make_spine_datamc_templates.py" --spine-xml "$SPINE_XML" --out "$SPINE_TEMPLATES_DIR" \
        --spine-data-tree "$SPINE_DATA_TREE" --systematics "$SPINE_SYST" ${SPINE_POTS[@]+"${SPINE_POTS[@]}"}
fi
if [ -n "$SPINE_TEMPLATES_DIR" ]; then
    SPINE_TEMPLATES=( "$SPINE_TEMPLATES_DIR"/*.xml "$SPINE_TEMPLATES_DIR"/*/*.xml )
    [ ${#SPINE_TEMPLATES[@]} -gt 0 ] || { echo "ERROR: no *.xml in $SPINE_TEMPLATES_DIR" >&2; exit 2; }
    echo "${#SPINE_TEMPLATES[@]} SPINE templates: the merge writes both sides"
    WRITE=both
fi

python3 "$HERE/make_datamc_merge_inputs.py" --templates "${TEMPLATES[@]}" --spine-xml "$SPINE_XML" \
    --config "$CONFIG" "${MAPS[@]}" --spine-data-tree "$SPINE_DATA_TREE"

python3 "$MERGE_DIR/make_overlap_friends.py" --gumple gumple_datamc_merge.xml --spine spine_datamc_merge.xml \
    --config merge_config_datamc.json --gumple-out-base "$MERGED/gumple" --spine-out-base "$MERGED/spine" \
    --write "$WRITE" --manifest merge_manifest_datamc.json --log merge_datamc.log -j "$JOBS" --no-next-hint ${MERGE_ARGS[@]+"${MERGE_ARGS[@]}"}

python3 "$HERE/make_sideband_templates.py" --templates "${TEMPLATES[@]}" --manifest merge_manifest_datamc.json \
    --out "$OUT_GUMPLE" "${MAPS[@]}"
if [ -n "$SPINE_TEMPLATES_DIR" ]; then
    ### the SPINE templates' data -> the data the merge matched (assumption: that is the right sample);
    ### specific files before the whole work/ directory
    SPINE_MAPS=( ${SPINE_EXTRA_MAPS[@]+"${SPINE_EXTRA_MAPS[@]}"}
        --path-map "work/sbnd_run1_dataaccess.root=$SPINE_WORK/sbnd_run1_data.root"
        --path-map "work/icarus_run2_dataaccess.root=$SPINE_WORK/icarus_run2_data.root"
        --path-map "work/icarus_run4_dataaccess.root=$SPINE_WORK/icarus_run4_data.root"
        --path-map "work/=$SPINE_WORK/" )
    SPINE_TREES=( ${SPINE_EXTRA_TREES[@]+"${SPINE_EXTRA_TREES[@]}"}
        --tree-map "events/sbnd_bnblight_full/selected=events/sbnd_bnblight/selected"
        --tree-map "events/icarus_run2_bnblight_full/selected=events/icarus_bnblight_run2/selected"
        --tree-map "events/icarus_run4_bnblight_full/selected=events/icarus_bnblight_run4/selected" )
    python3 "$HERE/make_sideband_templates.py" --side spine --templates "${SPINE_TEMPLATES[@]}" \
        --manifest merge_manifest_datamc.json --out "$OUT_SPINE" "${SPINE_MAPS[@]}" "${SPINE_TREES[@]}"
    echo "SPINE-only templates in $OUT_SPINE/SPINE/<directory>/"
fi
echo "done: Gumple-only templates in $OUT_GUMPLE/<SEL>/ (plot with plot_datamc_sidebands.sh)"
