# Publishing a paper

No build step is needed. A merge to `gh-pages` publishes the paper.

1. **Make a folder** `papers/<id>/`. The id uses lowercase letters, digits and hyphens only,
   for example `kappa-dec-bounds`.
2. **Add the text** as `papers/<id>/paper.md` (Markdown). Two optional extras:
   - Math: `$x^2$` inline, `$$\int f$$` on its own line.
   - A PDF in the same folder, such as `paper.pdf`.
3. **Add one entry** to `papers/index.json`:

   ```json
   {
     "id": "kappa-dec-bounds",
     "title": "…",
     "authors": "…",
     "date": "YYYY-MM-DD",
     "program": "Mathematics · DNUM",
     "status": "Working note",
     "abstract": "Two or three plain sentences.",
     "notice": "Optional caveat shown in a yellow box at the top of the paper.",
     "pdf": "paper.pdf",
     "source": "https://github.com/… (link to data and code, or null)"
   }
   ```

   Suggested `status` values: `Working note`, `Preprint`, `Submitted`, `Peer-reviewed`.
4. **Check it**: `python3 tools/check_site.py` must print `OK`. (`bash tools/test_check_site.sh` tests the checker itself.)
5. **Optional**: add or update a card in `data/work.json`, linking to
   `paper.html?id=<id>`.
6. Open a pull request into `gh-pages`. Merging it publishes the paper.

## Before publishing

- Anything marked private (for example the DNUM preprints P01 and P02) stays off the site until
  the Principal approves it.
- Label status honestly, and keep a paper's caveats in its `notice`.
- Make no novelty claim unless it has been checked.
- Remove any secret, personal path or private e-mail address.
