#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
# Hash source content, excluding generated publication metadata.
hash=$(python3 - <<'PY'
import hashlib,pathlib
h=hashlib.sha256()
for p in sorted(pathlib.Path('.').rglob('*')):
 if p.is_file() and not any(x.startswith('.') or x in ('_site','_updated.qmd','publication.sha256') for x in p.parts):
  h.update(str(p).encode()+b'\0'+p.read_bytes())
print(h.hexdigest())
PY
)
old=$(cat publication.sha256 2>/dev/null || true)
if [[ "$hash" != "$old" ]]; then
  printf 'Updated on: %s UTC\n' "$(date -u '+%Y-%m-%d %H:%M')" > _updated.qmd
fi
quarto publish gh-pages --no-browser
printf '%s\n' "$hash" > publication.sha256
git add _updated.qmd publication.sha256
if ! git diff --cached --quiet; then git commit -m 'Record published content timestamp'; fi
git push origin main
