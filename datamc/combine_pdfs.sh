#!/bin/bash
### Combine the PDFs in a directory into one file, in natural name order (plot_2 before plot_10).
### Uses the first available of: pypdf (python), qpdf, pdfunite, gs (Ghostscript), pdftk.
### With pypdf each input file also gets a bookmark (its name), handy for many plots.
### Run with -h for the options.
set -euo pipefail

DIR=""
OUT=""
PATTERN="*.pdf"
RECURSIVE=0
TOOL=auto
EXCLUDES=("combined*.pdf")

usage() {
cat <<EOF
Usage: $(basename "$0") DIR [options]
  -o, --out FILE      output PDF (default DIR/combined.pdf); never included as an input
  --pattern GLOB      which files ("$PATTERN"), e.g. "*_shapeonly*.pdf"
  --exclude GLOB      also leave out files matching GLOB (file name); repeatable. "combined*.pdf" is
                      always left out, so earlier combinations are never inputs ...
  --include-combined  ... unless this is given
  -r, --recursive     include subdirectories
  --tool T            auto, pypdf, qpdf, pdfunite, gs or pdftk ($TOOL)
  -h, --help
EOF
}
need() { [ $# -ge 2 ] && [ -n "$2" ] || { echo "ERROR: $1 needs a value" >&2; exit 2; }; }
while [ $# -gt 0 ]; do
    case "$1" in
        -o|--out)      need "$@"; OUT=$2; shift 2 ;;
        --pattern)     need "$@"; PATTERN=$2; shift 2 ;;
        -r|--recursive) RECURSIVE=1; shift ;;
        --tool)        need "$@"; TOOL=$2; shift 2 ;;
        --exclude)     need "$@"; EXCLUDES+=("$2"); shift 2 ;;
        --include-combined) INCLUDE_COMBINED=1; shift ;;
        -h|--help)     usage; exit 0 ;;
        -*)            echo "ERROR: unknown option $1 (see -h)" >&2; exit 2 ;;
        *)             [ -z "$DIR" ] || { echo "ERROR: only one directory (got $DIR and $1)" >&2; exit 2; }; DIR=$1; shift ;;
    esac
done
[ -n "$DIR" ] || { usage >&2; exit 2; }
[ -d "$DIR" ] || { echo "ERROR: directory $DIR not found" >&2; exit 2; }
OUT=${OUT:-$DIR/combined.pdf}
if [ "${INCLUDE_COMBINED:-0}" = 1 ]; then              # drop the default "combined*.pdf"
    kept=(); for x in "${EXCLUDES[@]}"; do [ "$x" = "combined*.pdf" ] || kept+=("$x"); done
    EXCLUDES=(${kept[@]+"${kept[@]}"})
fi
OUT_ABS=$(readlink -f "$OUT" 2>/dev/null || echo "$OUT")

### inputs: natural order, without the output file
FILES=()
depth=(-maxdepth 1); [ "$RECURSIVE" = 1 ] && depth=()
while IFS= read -r -d '' f; do
    [ "$(readlink -f "$f")" = "$OUT_ABS" ] && continue
    skip=0
    for x in ${EXCLUDES[@]+"${EXCLUDES[@]}"}; do
        case "$(basename "$f")" in $x) skip=1 ;; esac
    done
    [ "$skip" = 1 ] && continue
    FILES+=("$f")
done < <(find "$DIR" ${depth[@]+"${depth[@]}"} -type f -name "$PATTERN" -print0 | sort -zV)
[ ${#FILES[@]} -gt 0 ] || { echo "ERROR: no files matching '$PATTERN' in $DIR" >&2; exit 2; }

has_pypdf() { python3 -c "import pypdf" 2>/dev/null; }
if [ "$TOOL" = auto ]; then
    if has_pypdf; then TOOL=pypdf
    else for t in qpdf pdfunite gs pdftk; do command -v $t > /dev/null && { TOOL=$t; break; }; done
    fi
    [ "$TOOL" != auto ] || { echo "ERROR: none of pypdf, qpdf, pdfunite, gs, pdftk is available" >&2; exit 2; }
fi
mkdir -p "$(dirname "$OUT")"
tmp="$OUT.tmp.$$.pdf"                                 # written next to the output, renamed at the end
trap 'rm -f "$tmp"' EXIT

case "$TOOL" in
    pypdf)
        python3 - "$tmp" "${FILES[@]}" <<'EOF'
import os, sys
from pypdf import PdfReader, PdfWriter
out, files = sys.argv[1], sys.argv[2:]
w = PdfWriter()
for f in files:
    start = len(w.pages)
    try:
        r = PdfReader(f)
        for p in r.pages:
            w.add_page(p)
    except Exception as e:
        sys.exit(f"ERROR: cannot read {f}: {e}")
    if len(w.pages) > start:
        w.add_outline_item(os.path.splitext(os.path.basename(f))[0], start)
with open(out, "wb") as fh:
    w.write(fh)
EOF
        ;;
    qpdf)     qpdf --empty --pages "${FILES[@]}" -- "$tmp" ;;
    pdfunite) pdfunite "${FILES[@]}" "$tmp" ;;
    gs)       gs -q -dNOPAUSE -dBATCH -dSAFER -sDEVICE=pdfwrite -sOutputFile="$tmp" "${FILES[@]}" ;;
    pdftk)    pdftk "${FILES[@]}" cat output "$tmp" ;;
    *)        echo "ERROR: unknown tool $TOOL (see -h)" >&2; exit 2 ;;
esac
mv -f "$tmp" "$OUT"
trap - EXIT
echo "combined ${#FILES[@]} PDF(s) into $OUT (with $TOOL)"
