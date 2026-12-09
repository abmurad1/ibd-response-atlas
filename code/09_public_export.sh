#!/usr/bin/env bash
# Prepare the public repository in work/public_repo/: the committed files of this working
# repository minus the internal ones, as a fresh history with one commit and the tag v<version>.
# Nothing is pushed: the author adds the remote and pushes himself (RELEASE_CHECKLIST.md, step 8).
#   code/09_public_export.sh          refuses unless code/08_release.py --check passes
#   code/09_public_export.sh --draft  builds it anyway, for a look before release day
set -euo pipefail
cd "$(dirname "$0")/.."
VER="$(tr -d '[:space:]' < config/VERSION)"
if [[ "${1:-}" != "--draft" ]]; then .venv/bin/python -I code/08_release.py --check; fi
if [[ -n "$(git status --porcelain)" ]]; then echo "commit or discard local changes first"; exit 1; fi
# the public commit must carry the author's public identity (for GitHub, the account's noreply address),
# not this machine's user and host name
if [[ "${1:-}" != "--draft" && ( -z "${GIT_AUTHOR_EMAIL:-}" || -z "${GIT_COMMITTER_EMAIL:-}" ) ]]; then
  echo "set GIT_AUTHOR_NAME, GIT_AUTHOR_EMAIL, GIT_COMMITTER_NAME and GIT_COMMITTER_EMAIL first"; exit 1
fi
# explicit allowlist of what is published; everything else (handover, status log, assistant rules,
# release checklist, venue and review notes, the paper outline) stays in the private working repository
INCLUDE='^(README\.md|LICENSE|CITATION\.cff|\.gitignore|\.github/.+|code/.+|config/.+|data/.+|site/.+|deploy/.+|checks/.+|docs/.+|env/.+|notes/prior_art\.md|results/resource/.+)$'
OUT=work/public_repo
rm -rf "$OUT" && mkdir -p "$OUT"
git ls-files | grep -E "$INCLUDE" | while IFS= read -r f; do mkdir -p "$OUT/$(dirname "$f")"; cp -p "$f" "$OUT/$f"; done
cd "$OUT"
git init -q -b main
git add -A
git commit -q -m "IBD Response Atlas ${VER}" -m "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>"
git tag -a "${VER}" -m "IBD Response Atlas ${VER}"
echo "public repository ready in $(pwd): $(git ls-files | wc -l | tr -d ' ') files, tag ${VER}"
echo "left out: $(cd ../.. && git ls-files | grep -Evc "$INCLUDE") files not on the allowlist (see INCLUDE in this script)"
echo "the author pushes it: git -C $(pwd) remote add origin <repository URL> && git -C $(pwd) push -u origin main --tags"
