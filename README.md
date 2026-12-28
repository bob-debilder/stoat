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
