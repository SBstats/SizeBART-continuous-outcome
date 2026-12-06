# Sourced by setup.sh, submit.sh and meff.sbatch, from the meff-study/ folder.
# 1) refuses a path with spaces (R and the drivers break on them), 2) gives R a temp directory that exists
# (some cluster login nodes set TMPDIR to a missing path), 3) loads R.
case "$(pwd)" in
  *" "*) echo "ERROR: the path contains a space: $(pwd). Upload meff-study/ to a path without spaces." >&2
         return 1 2>/dev/null || exit 1 ;;
esac
if [[ -z "${TMPDIR:-}" || ! -d "${TMPDIR}" ]]; then export TMPDIR="/tmp/${USER}"; mkdir -p "${TMPDIR}"; fi
if ! command -v Rscript >/dev/null 2>&1; then
  module load R/4.3 || { echo "ERROR: 'module load R/4.3' failed" >&2; return 1 2>/dev/null || exit 1; }
fi
