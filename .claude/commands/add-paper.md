---
description: Add one or more papers to the CV by PubMed ID, rebuild, and show the result
argument-hint: PMID [PMID ...]
allowed-tools: Bash(./refresh.sh), Bash(git status*), Bash(git diff*), Read, Edit, Grep
---

Add these PubMed IDs to the CV: $ARGUMENTS

1. For each PMID, check it isn't already in `my_bibliography.nbib` or in
   `extra_pmids:` in `cv_data.yml`. Look up first author, journal and year
   (PubMed connector if available).
2. Append each new one under `extra_pmids:` in `cv_data.yml`, keeping the
   2-space indentation, with a comment like `# Smith et al, CMAJ 2026`.
3. Run `./refresh.sh` and confirm the publication count went up by the
   number added (the `Publications: X before -> Y now` line).
4. Show the diff summary, then continue with step 4 of `/refresh-cv`
   (commit, and push only after Steve says yes).
