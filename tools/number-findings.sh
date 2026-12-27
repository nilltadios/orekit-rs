#!/usr/bin/env bash
# After a merge: gives the findings NEW-1, NEW-2, ... of a branch the numbers after the last one, everywhere. If others were added in the
# meantime, revert the commit made with it, merge them and run it again.
# Without "checked" it only shows which older findings may be the same defect. One that is gets no number: what is new in it goes into the older entry.
set -euo pipefail
cd "$(dirname "$0")/.."
doc=docs/UPSTREAM-FINDINGS.md
if [[ ${1:-} != checked ]]; then
  uv run --no-project python tools/similar-findings.py
  echo; echo "Compare them in the Java source, join those that are the same, then: tools/number-findings.sh checked"; exit 1
fi
uv run --no-project python tools/similar-findings.py > /dev/null   # stops for a finding that does not name the place in the code
last=$(rg -oN '^\*\*F.*?\.' $doc | rg -o 'F[0-9]+' | tr -d F | sort -n | tail -1)
new=$(rg -oN '^\*\*NEW-[0-9]+' $doc | rg -o '[0-9]+' | sort -n | tail -1)
files=$(rg -l 'NEW-[0-9]' README.md docs bridge/src src tools -g '!PORTING.md' -g '!number-findings.sh')
LAST=$last perl -pi -e 's/NEW-(\d+)/"F" . ($ENV{LAST} + $1)/ge' $files
perl -pi -e "s/reproduces F1 to F$last\b/reproduces F1 to F$((last + new))/" $doc
echo "NEW-1 to NEW-$new are now F$((last + 1)) to F$((last + new))"
