# Open issues

Next free number: **ISSUE-012**

## Template

```markdown
### ISSUE-NNN: <title>
- Reported: YYYY-MM-DD
- Type: bug | cran | feature | breaking | docs | ci
- Planned bump: patch | minor | major
- Status: open | in progress | blocked
- Description:
- Analysis:
- Plan:
```

When resolved, add `Resolved / Version / Files / Commit / Verification` and move the entry to the top of `RESOLVED.md`.

---

### ISSUE-008: create.outlier() does not shift the first column
- Reported: 2026-11-26
- Type: bug
- Planned bump: patch (major if the maintainer treats it as a change of output)
- Status: blocked (needs maintainer decision)
- Description: In 1.2.0 the first random vector is computed and then overwritten without being added to `umod[idx,1]`. 1.1.2 on CRAN replaced columns 1 to 3.
- Analysis: `R/filest.R`, `create.outlier()`. 1.2.x also adds noise to the old values instead of replacing them, so output differs from CRAN 1.1.2 either way.
- Plan: confirm intent, add `umod[idx,1] = umod[idx,1] + rn`, add a regression test, describe it in NEWS.md before submitting.

### ISSUE-009: LICENSE copyright holder differs from CRAN
- Reported: 2026-11-26
- Type: docs
- Planned bump: patch
- Status: blocked (needs maintainer decision)
- Description: CRAN 1.1.2 says "Kridsadakorn Chaichoompu", GitHub says "University of Liege" (2022).
- Analysis: if the university holds copyright, `Authors@R` should also list it with role "cph".
- Plan: confirm the holder, then align `LICENSE` and `Authors@R`.
