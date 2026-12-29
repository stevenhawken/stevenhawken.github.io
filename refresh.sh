#!/usr/bin/env bash
# Deterministic site/CV rebuild.
#  1. Picks up a newer My NCBI export from ~/Downloads (any *bibliography*.nbib,
#     e.g. "mybibliography.nbib" or "mybibliography (1).nbib") and copies it
#     in as my_bibliography.nbib. The file in Downloads is left alone.
#  2. Clears the CV freeze cache (freeze: auto won't re-execute cv.qmd when only
#     cv_data.yml or live Scholar/PubMed data changed), then renders to docs/.
#  3. Reports the publication count before -> after, and the changed files.
# It never commits or pushes.
set -euo pipefail
cd "$(dirname "$0")"

LOG=_pubmed_fetch.log
count_from_log() {
  [ -f "$LOG" ] && grep 'FINAL:' "$LOG" | tail -1 | sed -E 's/.*FINAL: ([0-9]+).*/\1/' || true
}

echo "==> Looking for a newer My NCBI export in ~/Downloads"
newest=$(ls -t "$HOME"/Downloads/*[Bb]ibliography*.nbib 2>/dev/null | head -1 || true)
if [ -n "$newest" ] && { [ ! -f my_bibliography.nbib ] || [ "$newest" -nt my_bibliography.nbib ]; }; then
  if grep -qE '^(PMID- )?[0-9]{6,9}' "$newest"; then
    cp "$newest" my_bibliography.nbib
    echo "    Using: $newest ($(grep -cE '^(PMID- )?[0-9]{6,9}' my_bibliography.nbib) PMIDs)"
  else
    echo "    Skipped $newest: it doesn't look like a PMID/MEDLINE export"
  fi
else
  echo "    None newer than my_bibliography.nbib; keeping the current file"
fi

before=$(count_from_log)

echo "==> Clearing _freeze/cv (forces CV re-execution)"
rm -rf _freeze/cv

echo "==> Rendering site (pulls publications live from Scholar + PubMed)"
quarto render

after=$(count_from_log)
echo ""
echo "==> Publications: ${before:-?} before -> ${after:-?} now"
tail -1 "$LOG" 2>/dev/null || true
grep -q 'falling back' <(tail -20 "$LOG" 2>/dev/null) && \
  echo "    WARNING: fell back to PubMed search; check my_bibliography.nbib"

echo ""
echo "==> Changed files:"
git status --short
