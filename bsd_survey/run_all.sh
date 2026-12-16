#!/usr/bin/env bash
# Run every test case in parallel. Cases with a finished result are skipped,
# so the script can be re-run to resume an interrupted survey.
#
#   bash run_all.sh [JOBS] [TIMEOUT] [BITS] [SEED]
#
# Defaults: 12 parallel jobs, 24h per case, 200 bits, seed 0.
# Environment: SAGE (default: sage), RESULTS (default: results), ONLY (a file
# of case ids to restrict to), and PYTHONPATH must make discontinuous_groups
# and darmonpoints importable.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
JOBS="${1:-12}"
TIMEOUT="${2:-24h}"
BITS="${3:-200}"
SEED="${4:-0}"
SAGE="${SAGE:-sage}"
RESULTS="${RESULTS:-results}"
cd "$HERE"
mkdir -p cases "$RESULTS" "$RESULTS/logs"

python3 - <<'EOF'
import json, pathlib
cases = []
for name in ("data/candidates.json", "data/extra_candidates.json", "data/g2db_candidates.json"):
    path = pathlib.Path(name)
    if path.exists():
        cases += json.loads(path.read_text())["candidates"]
for c in cases:
    pathlib.Path("cases", c["id"] + ".json").write_text(json.dumps(c, indent=1))
print(len(cases), "cases")
EOF

# Preparse once so parallel workers do not race on run_case.sage.py.
"$SAGE" --preparse run_case.sage

todo=()
for c in cases/*.json; do
    id="$(basename "$c" .json)"
    # ONLY=<file>: run only the case ids listed in that file (one per line).
    if [[ -n "${ONLY:-}" ]] && ! grep -qxF "$id" "$ONLY"; then
        continue
    fi
    out="$RESULTS/$id.json"
    if [[ -f "$out" ]] && python3 -c "import json,sys; sys.exit(json.load(open('$out'))['status'] in ('running',))"; then
        continue
    fi
    todo+=("$id")
done
echo "${#todo[@]} cases to run with $JOBS jobs, timeout $TIMEOUT, $BITS bits, seed $SEED"

export SAGE TIMEOUT BITS SEED RESULTS
printf '%s\n' "${todo[@]}" | xargs -P "$JOBS" -I{} bash -c '
    id="$1"
    start=$(date +%s)
    timeout "$TIMEOUT" "$SAGE" -python run_case.sage.py "cases/$id.json" "$RESULTS/$id.json" \
        --bits "$BITS" --seed "$SEED" > "$RESULTS/logs/$id.log" 2>&1
    rc=$?
    if [[ $rc -eq 124 ]]; then
        python3 - "$id" "$TIMEOUT" <<EOF
import json, sys
from pathlib import Path
i, t = sys.argv[1], sys.argv[2]
import os
p = Path(os.environ["RESULTS"], i + ".json")
r = json.loads(p.read_text()) if p.exists() else {"id": i}
r["status"] = "timeout"
r["reason"] = "killed after " + t
p.write_text(json.dumps(r, indent=1))
EOF
    fi
    echo "$id finished rc=$rc in $(( $(date +%s) - start ))s"
' _ {}
