# STOAT

Quarto source for stoat.ca. Requires Quarto, Python 3, Git and GitHub CLI for initial setup.

Preview: `quarto preview`

Create a GitHub repository (only if one does not already exist):

```sh
git init -b main
git add .
git commit -m 'Initial STOAT website'
gh repo create bob-debilder/stoat --public --source=. --remote=origin --push
./publish.sh
```

Configure GitHub Pages to serve the gh-pages branch and configure the stoat.ca DNS records in Cloudflare. Verify HTTPS before relying on the custom domain. For later changes commit and push source changes, then run `./publish.sh`.

The timestamp script compares source hashes and records the successful publication hash. A failed publish may leave a modified local timestamp; rerunning after success records it. GoatCounter is deferred until the site-specific tracking identifier is supplied. The mascot square is intentionally empty. Section pages are placeholders, not invented research articles.

## Essay citation standard

Every STOAT essay must end with a **Cite as:** line in both the HTML and downloadable PDF editions: author surname and initials, publication year, full title and subtitle in italics, STOAT, and the canonical HTTPS essay URL. For example: `**Cite as:** de Bilder, R. (2026). *From TEXTFORM to Quarto: Forty-six years of scientific computing*. STOAT. <https://stoat.ca/computing-history/from-textform-to-quarto.html>`
