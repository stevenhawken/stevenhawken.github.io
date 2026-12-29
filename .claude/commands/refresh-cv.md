---
description: Guided CV/site refresh — update cv_data.yml, rebuild, commit, and publish
allowed-tools: Bash(./refresh.sh), Bash(git *), Read, Edit, Grep, Glob
---

You are refreshing the live CV/website (stevenhawken.ca). Follow these steps in order.

## 1. Ask what's new

Ask the user what has changed since the last refresh. Possibilities:

- New grants, invited talks, trainees, teaching, honours, editorial/review or
  thesis examiner roles → edit the matching section of `cv_data.yml`.
  YAML is whitespace-sensitive: keep the existing 2-space indentation and
  quoting style; edit only the relevant block.
- New publications → Steve adds them to My NCBI and exports the bibliography
  (MEDLINE or PMID list). He can leave the export in ~/Downloads under any
  name containing "bibliography" (e.g. `mybibliography.nbib`): `refresh.sh`
  copies the newest one in as `my_bibliography.nbib`. Don't scrape My NCBI.
- A single missing paper given by PubMed ID → add it to `extra_pmids:` in
  `cv_data.yml` with a short comment (first author, journal, year; look it up
  with the PubMed connector if available). Or use `/add-paper PMID`.
  A wrongly attributed paper (different S. Hawken) → add its PMID to
  `exclude_pmids:`.
- Prose changes → edit `index.qmd`, `software_and_web_tools.qmd`, or
  `resources.qmd`.
- "Nothing to add, just pull pubs" → skip straight to step 2.

## 2. Build

Before building, run `git status --short` and mention any uncommitted edits
already in the folder: they are Steve's work, keep them and include them.
If git fails with "mmap failed" or similar, the folder is in iCloud Drive and
some files are offloaded: ask Steve to right-click the folder in Finder and
choose "Keep Downloaded", then retry.

Run `./refresh.sh`. It reports the publication count before -> after. It clears `_freeze/cv` (required — `freeze: auto` won't
re-execute the CV otherwise), re-pulls publications from Google Scholar and
PubMed, and renders to `docs/`.

If the Google Scholar pull errors (rate limiting), rerun `./refresh.sh` once
or twice before troubleshooting further.

## 3. Review

Show the user:
- `git status --short` and a concise summary of the diff (source files AND
  what changed in `docs/` — e.g., how many new publications appeared).
- Sanity checks: new publications present? (the last `FINAL:` line in
  `_pubmed_fetch.log` should match the My NCBI count) citation counts updated? no
  sections accidentally emptied?

## 4. Commit and publish

- Stage everything (`git add -A`) — the rendered `docs/` MUST be committed;
  GitHub Pages serves the committed `docs/` on `main`, there is no CI.
- Commit with a descriptive message summarizing what changed.
- Ask the user to confirm, then `git push origin main`. Never push without
  an explicit yes in the conversation.
- If the push has no working GitHub sign-in, tell Steve to open GitHub
  Desktop and click "Push origin" (the commit is already made).
- Remind them the live site updates in ~1–2 minutes at
  https://www.stevenhawken.ca.

If `git push` prompts for credentials, don't retry: use the GitHub Desktop
route above.
