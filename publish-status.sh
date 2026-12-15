#!/bin/bash
set -eu
export PATH="$HOME/.local/bin:$PATH" GIT_TERMINAL_PROMPT=0
test "$(git branch --show-current)" = main
test "$(git remote get-url --push origin)" = https://github.com/Vilin97/abc-search.git
git fetch -q origin main
git merge-base --is-ancestor origin/main HEAD
# Never push unrelated local commits, including changes staged by a researcher.
test -z "$(git log --format=%H origin/main..HEAD -- . ':(exclude)STATUS.md' ':(exclude)status.json' ':(exclude)checked-height.svg')"
.venv/bin/python public_status.py
git commit --only -m "Update search status $(date -u +%FT%TZ)" -- STATUS.md status.json checked-height.svg
git push origin HEAD:main
