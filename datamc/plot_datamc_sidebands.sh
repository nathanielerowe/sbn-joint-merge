#!/bin/bash
### Data/MC plots of the sideband templates (from run_datamc_sidebands.sh) with PROfit, standalone:
### for each detector, selection and variable, fill the templates' BRANCH / BINS placeholders and run
###   PROfit -x <mc> --data <data> --force -t <tag> -o datamc [--shapeonly] plot
### The Gumple binnings are those of cafpyana's autoxml/test_datamc.sh. Run with -h for the options.
set -euo pipefail

SIDE=gumple
TEMPLATES=""                                  # default per side, below
OUT=$PWD/sideband_plots
PROFIT=/flare/neutrinoGPU/SBN_PROfit/marks_develop/Elephant_Vanishes/build/bin/PROfit
SELECTIONS="GUMP MAPLEMP"
DETS="sbnd icarus2 icarus4"
VARS=""                                       # default per side, below
GUMPLE_VARS="slc_vtx_x slc_vtx_y slc_vtx_z mu_chi2_of_mu_cand prot_chi2_of_prot_cand prot_chi2_of_mu_cand mu_chi2_of_prot_cand"
SPINE_VARS="reco_vertex_x reco_vertex_y reco_vertex_z reco_visible_energy reco_leading_muon_muon_softmax reco_leading_proton_proton_softmax"
MODE=abs
TAG=""
JOBS=8
KEEP=0
SETUP=""
THREADS=1
PROFIT_ARGS=""

usage() {
cat <<EOF
Usage: $(basename "$0") [options]
  --side S            gumple (Gumple-only templates, <templates>/<SEL>/) or spine (SPINE-only templates,
                      <templates>/SPINE/<run>/) ($SIDE)
  --templates DIR     sideband templates (gumple: /flare/neutrinoGPU/SBN_PROfit/datamc_gumple_only,
                      spine: /flare/neutrinoGPU/SBN_PROfit/datamc_spine_only)
  --out DIR           where the plots and logs go ($OUT)
  --profit EXE        PROfit executable ($PROFIT)
  --setup FILE        source FILE first (the script that sets up ROOT/PROfit, e.g. LD_LIBRARY_PATH)
  --selections "S ..."  Gumple selections ("$SELECTIONS"; not used for spine)
  --dets "D ..."      sbnd / icarus2 / icarus4 ("$DETS")
  --vars "V ..."      variables (branches of the trees). Defaults and known binnings:
                      gumple: "$GUMPLE_VARS"
                        also mu_end_x/y/z, p_end_x/y/z, mu_len (SBND), del_Tp, del_p, p_ke, n_pfp, nu_E_calo
                      spine:  "$SPINE_VARS"
                        also reco_leading_muon_end_x/z, reco_leading_muon_primary_softmax,
                        reco_leading_proton_primary_softmax
  --mode M            abs, shapeonly or both ($MODE)
  --tag T             added to every plot name (GumpleOnly / SPINEOnly)
  -j, --jobs N        PROfit jobs at once ($JOBS)
  --threads N         threads per PROfit job, PROfit -n ($THREADS); jobs x threads should not exceed the cores
  --profit-args "..." further PROfit options for every job
  --keep              keep the filled XMLs (tmp_*.xml) for debugging
  -h, --help
Plots and one log per plot (<name>.log) go to --out. Each variable's MC is processed once: with --mode
both the second plot reuses PROfit's cache (<tag>_prop.bin / _syst.bin / _data.bin) and only plots.
EOF
}
need() { [ $# -ge 2 ] && [ -n "$2" ] || { echo "ERROR: $1 needs a value" >&2; exit 2; }; }
while [ $# -gt 0 ]; do
    case "$1" in
        --side)       need "$@"; SIDE=$2; shift 2 ;;
        --templates)  need "$@"; TEMPLATES=$2; shift 2 ;;
        --out)        need "$@"; OUT=$2; shift 2 ;;
        --profit)     need "$@"; PROFIT=$2; shift 2 ;;
        --setup)      need "$@"; SETUP=$2; shift 2 ;;
        --selections) need "$@"; SELECTIONS=$2; shift 2 ;;
        --dets)       need "$@"; DETS=$2; shift 2 ;;
        --vars)       need "$@"; VARS=$2; shift 2 ;;
        --mode)       need "$@"; MODE=$2; shift 2 ;;
        --tag)        need "$@"; TAG=$2; shift 2 ;;
        -j|--jobs)    need "$@"; JOBS=$2; shift 2 ;;
        --threads)    need "$@"; THREADS=$2; shift 2 ;;
        --profit-args) need "$@"; PROFIT_ARGS=$2; shift 2 ;;
        --keep)       KEEP=1; shift ;;
        -h|--help)    usage; exit 0 ;;
        *)            echo "ERROR: unknown option $1 (see -h)" >&2; exit 2 ;;
    esac
done
case "$MODE" in abs|shapeonly|both) ;; *) echo "ERROR: --mode must be abs, shapeonly or both" >&2; exit 2 ;; esac
case "$SIDE" in
    gumple) TEMPLATES=${TEMPLATES:-/flare/neutrinoGPU/SBN_PROfit/datamc_gumple_only}; VARS=${VARS:-$GUMPLE_VARS}; TAG=${TAG:-GumpleOnly} ;;
    spine)  TEMPLATES=${TEMPLATES:-/flare/neutrinoGPU/SBN_PROfit/datamc_spine_only};  VARS=${VARS:-$SPINE_VARS};  TAG=${TAG:-SPINEOnly}
            SELECTIONS=SPINE ;;
    *)      echo "ERROR: --side must be gumple or spine" >&2; exit 2 ;;
esac
if [ -n "$SETUP" ]; then
    [ -f "$SETUP" ] || { echo "ERROR: --setup $SETUP not found" >&2; exit 2; }
    set +eu; source "$SETUP"; set -eu                 # setup scripts often use unset variables
fi
command -v "$PROFIT" > /dev/null || { echo "ERROR: PROfit executable '$PROFIT' not found (pass --profit)" >&2; exit 2; }
### preflight: PROfit must start in THIS environment (aliases / shell functions / unexported variables
### of the interactive shell are not available to a script)
if ! out=$("$PROFIT" -h 2>&1); then
    echo "ERROR: '$PROFIT -h' fails in this script's environment:" >&2
    echo "$out" | head -3 | sed 's/^/    /' >&2
    if echo "$out" | grep -q "shared libraries"; then
        echo "  ROOT's libraries are not found. In the shell where PROfit works, check 'type PROfit' (an alias or" >&2
        echo "  function is not seen by scripts) and run 'export LD_LIBRARY_PATH', or pass --setup <your ROOT/PROfit setup script>." >&2
    fi
    exit 2
fi
TEMPLATES=$(readlink -f "$TEMPLATES")

### Gumple binnings (from cafpyana's autoxml/test_datamc.sh)
declare -A COMMON=(
    [del_Tp]='<bins unit ="Transverse momenta [GeV/c]" edges="0.0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 1.0"/>'
    [slc_vtx_y]='<bins unit ="Vertex y [cm]" min="-200" max="200" nbins="20"/>'
    [del_p]='<bins unit ="Missing momenta [GeV/c]" min="0" max="1.5" nbins="15"/>'
    [mu_end_y]='<bins unit ="Muon end y [cm]" min="-200" max="200" nbins="20"/>'
    [p_end_y]='<bins unit ="Proton candidate end y [cm]" min="-200" max="200" nbins="20"/>'
    [p_ke]='<bins unit ="Proton candidate KE [GeV]" min="0" max="1" nbins="20"/>'
    [n_pfp]='<bins unit ="Number of pfp" min="1.5" max="5.5" nbins="4"/>'
    [mu_chi2_of_mu_cand]='<bins unit ="muon #chi^{2}_{#mu}" edges="0 5 10 15 20 25 30 40"/>'
    [prot_chi2_of_prot_cand]='<bins unit ="proton #chi^{2}_{p}" min="0" max="90" nbins="18"/>'
    [prot_chi2_of_mu_cand]='<bins unit ="muon #chi^{2}_{p}" min="80" max="320" nbins="24"/>'
    [mu_chi2_of_prot_cand]='<bins unit ="proton #chi^{2}_{#mu}" min="0" max="90" nbins="18"/>'
)
declare -A ICARUS=(
    [slc_vtx_x]='<bins unit ="Vertex x [cm]" min="-400" max="400" nbins="20"/>'
    [slc_vtx_z]='<bins unit ="Vertex Z [cm]" min="-900" max="900" nbins="25"/>'
    [mu_end_x]='<bins unit ="Muon end x [cm]" min="-400" max="400" nbins="20"/>'
    [mu_end_z]='<bins unit ="Muon end z [cm]" min="-900" max="900" nbins="25"/>'
    [p_end_x]='<bins unit ="Proton candidate end x [cm]" min="-400" max="400" nbins="20"/>'
    [p_end_z]='<bins unit ="Proton candidate end z [cm]" min="-900" max="900" nbins="25"/>'
)
declare -A SBND=(
    [slc_vtx_x]='<bins unit ="Vertex x [cm]" min="-200" max="200" nbins="20"/>'
    [slc_vtx_z]='<bins unit ="Vertex Z [cm]" min="0" max="500" nbins="25"/>'
    [mu_end_x]='<bins unit ="Muon end x [cm]" min="-200" max="200" nbins="20"/>'
    [mu_end_z]='<bins unit ="Muon end z [cm]" min="0" max="500" nbins="25"/>'
    [p_end_x]='<bins unit ="Proton candidate end x [cm]" min="-200" max="200" nbins="20"/>'
    [p_end_z]='<bins unit ="Proton candidate end z [cm]" min="0" max="500" nbins="25"/>'
    [mu_len]='<bins unit ="Muon length [cm]" min="40" max="400" nbins="18"/>'
)
declare -A NU_E_EDGES=(
    [GUMP]="0.3 0.4 0.45 0.5 0.55 0.6 0.65 0.7 0.75 0.8 0.85 0.9 0.95 1.0 1.5"
    [MAPLEMP]="0.3 0.5 0.55 0.6 0.65 0.7 0.75 0.8 0.85 0.9 0.95 1.0 1.05 1.10 1.25 1.5"
    [MAPLENP]="0.3 0.4 0.45 0.5 0.55 0.6 0.65 0.7 0.75 0.8 0.85 0.9 0.95 1.0 1.5"
)
### SPINE variables (vertex / track-end ranges as for Gumple; scores and energy as in SPINE's XMLs)
declare -A SPINE_COMMON=(
    [reco_vertex_y]='<bins unit ="Vertex y [cm]" min="-200" max="200" nbins="20"/>'
    [reco_visible_energy]='<bins unit ="Reconstructed visible energy [GeV]" edges="0.3 0.4 0.46 0.52 0.58 0.64 0.7 0.76 0.82 0.88 0.94 1.0 1.06 1.13 1.2 1.3 1.5"/>'
    [reco_leading_muon_muon_softmax]='<bins unit ="Reco Muon Score" min="0.3" max="1.0" nbins="14"/>'
    [reco_leading_proton_proton_softmax]='<bins unit ="Reco Proton Score" min="0.4" max="1.0" nbins="20"/>'
    [reco_leading_muon_primary_softmax]='<bins unit ="Reco Muon Primary Score" min="0.8" max="1.0" nbins="20"/>'
    [reco_leading_proton_primary_softmax]='<bins unit ="Reco Proton Primary Score" min="0.1" max="1.0" nbins="20"/>'
)
declare -A SPINE_SBND=(
    [reco_vertex_x]='<bins unit ="Vertex x [cm]" min="-200" max="200" nbins="20"/>'
    [reco_vertex_z]='<bins unit ="Vertex z [cm]" min="0" max="500" nbins="25"/>'
    [reco_leading_muon_end_x]='<bins unit ="Muon end x [cm]" min="-200" max="200" nbins="20"/>'
    [reco_leading_muon_end_z]='<bins unit ="Muon end z [cm]" min="0" max="500" nbins="25"/>'
)
declare -A SPINE_ICARUS=(
    [reco_vertex_x]='<bins unit ="Vertex x [cm]" min="-400" max="400" nbins="20"/>'
    [reco_vertex_z]='<bins unit ="Vertex z [cm]" min="-900" max="900" nbins="25"/>'
    [reco_leading_muon_end_x]='<bins unit ="Muon end x [cm]" min="-400" max="400" nbins="20"/>'
    [reco_leading_muon_end_z]='<bins unit ="Muon end z [cm]" min="-900" max="900" nbins="25"/>'
)
bins_of() {        # bins_of DET SEL VAR
    local det=$1 sel=$2 v=$3
    if [ "$SIDE" = spine ]; then
        if [ "$det" = sbnd ] && [ -n "${SPINE_SBND[$v]+x}" ]; then echo "${SPINE_SBND[$v]}"; return 0; fi
        if [ "$det" != sbnd ] && [ -n "${SPINE_ICARUS[$v]+x}" ]; then echo "${SPINE_ICARUS[$v]}"; return 0; fi
        if [ -n "${SPINE_COMMON[$v]+x}" ]; then echo "${SPINE_COMMON[$v]}"; fi
        return 0
    fi
    if [ "$v" = nu_E_calo ]; then echo "<bins unit =\"Reconstructed neutrino energy [GeV]\" edges=\"${NU_E_EDGES[$sel]}\"/>"; return; fi
    if [ "$det" = sbnd ] && [ -n "${SBND[$v]+x}" ]; then echo "${SBND[$v]}"; return; fi
    if [ "$det" != sbnd ] && [ -n "${ICARUS[$v]+x}" ]; then echo "${ICARUS[$v]}"; return; fi
    if [ -n "${COMMON[$v]+x}" ]; then echo "${COMMON[$v]}"; fi
    return 0                       # unknown variable: empty output (reported as skipped), not an error exit
}
files_of() {       # files_of DET SEL -> "mc data" (relative to the templates directory)
    if [ "$SIDE" = spine ]; then
        local run
        case "$1" in sbnd) run=sbnd_run1 ;; icarus2) run=icarus_run2 ;; icarus4) run=icarus_run4 ;; *) echo ""; return ;; esac
        echo "SPINE/$run/spine_bash_rwt_$run.xml SPINE/$run/spine_data_bash_$run.xml"; return
    fi
    case "$1" in
        sbnd)    echo "$2/sbnd_bash_rwt_$2.xml $2/sbnd_data_bash_$2.xml" ;;
        icarus2) echo "$2/icarus2_bash_rwt_$2.xml $2/icarus_data2_bash_$2.xml" ;;
        icarus4) echo "$2/icarus4_bash_rwt_$2.xml $2/icarus4_data_bash_$2.xml" ;;
        *)       echo "" ;;
    esac
}
throttle() { while (( $(jobs -rp | wc -l) >= JOBS )); do wait -n || true; done; }

mkdir -p "$OUT" && cd "$OUT"
cores=$(nproc 2>/dev/null || echo 0)
if [ "$cores" -gt 0 ] && [ $((JOBS * THREADS)) -gt "$cores" ]; then
    echo "WARNING: $JOBS jobs x $THREADS threads > $cores cores: oversubscribed, likely slower" >&2
fi
n=0; skipped=()
total=0
for sel in $SELECTIONS; do for det in $DETS; do
    read -r mcf dataf <<< "$(files_of "$det" "$sel")"
    [ -n "$mcf" ] && [ -f "$TEMPLATES/$mcf" ] && [ -f "$TEMPLATES/$dataf" ] || continue
    for v in $VARS; do [ -n "$(bins_of "$det" "$sel" "$v")" ] || continue
        for m in $([ "$MODE" = both ] && echo "abs shapeonly" || echo "$MODE"); do total=$((total + 1)); done; done
done; done
echo "$total plot(s): $JOBS at a time, $THREADS thread(s) each; output in $OUT"
progress=$OUT/.progress.$$; : > "$progress"
for sel in $SELECTIONS; do
    for det in $DETS; do
        read -r mcf dataf <<< "$(files_of "$det" "$sel")"
        [ -n "$mcf" ] || { echo "ERROR: unknown detector $det (sbnd, icarus2, icarus4)" >&2; exit 2; }
        MC=$TEMPLATES/$mcf; DATA=$TEMPLATES/$dataf
        if [ ! -f "$MC" ] || [ ! -f "$DATA" ]; then skipped+=("$sel/$det (no $MC or $DATA)"); continue; fi
        for v in $VARS; do
            b=$(bins_of "$det" "$sel" "$v")
            if [ -z "$b" ]; then skipped+=("$sel/$det/$v (no binning; add it to this script)"); continue; fi
            ### one job per variable: PROfit processes the MC once (cached in ${T}_prop.bin / _syst.bin /
            ### _data.bin under the shared tag), and every further mode only loads the cache and plots
            T="${det}_${sel}_${v}_${TAG}"
            modes=$([ "$MODE" = both ] && echo "abs shapeonly" || echo "$MODE")
            throttle
            (
                rm -f "${T}"_*.bin                              # never reuse a cache from an earlier run
                sed -e "s|BRANCH|$v|g" -e "s|BINS|$b|g" "$MC"   > "tmp_$T.xml"
                sed -e "s|BRANCH|$v|g" -e "s|BINS|$b|g" "$DATA" > "tmp_${T}_data.xml"
                for m in $modes; do
                    opt=(); [ "$m" = shapeonly ] && opt=(--shapeonly)
                    start=$SECONDS
                    if "$PROFIT" -n "$THREADS" $PROFIT_ARGS -x "tmp_$T.xml" --data "tmp_${T}_data.xml" --force -t "$T" -o "datamc_$m" ${opt[@]+"${opt[@]}"} plot > "${T}_$m.log" 2>&1
                    then st="ok    "; else st="FAILED"; fi
                    if command -v flock > /dev/null; then         # atomic: no two plots get the same number
                        k=$( { flock 9; echo x >> "$progress"; wc -l < "$progress"; } 9> "$progress.lock" )
                    else echo x >> "$progress"; k=$(wc -l < "$progress"); fi
                    echo "  [$k/$total] $st ${T}_$m  ($((SECONDS - start)) s)$([ "$st" = FAILED ] && echo "  see $OUT/${T}_$m.log")"
                done
                [ "$KEEP" = 1 ] || rm -f "tmp_$T.xml" "tmp_${T}_data.xml" "${T}"_*.bin
            ) &
            for m in $modes; do n=$((n + 1)); done
        done
    done
done
wait
rm -f "$progress" "$progress.lock"
echo "$n plot(s) in $OUT"
for s in ${skipped[@]+"${skipped[@]}"}; do echo "  skipped: $s"; done
