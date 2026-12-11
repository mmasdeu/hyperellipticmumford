#!/usr/bin/env bash
# Pull the latest survey results from the compute server, rebuild the
# databases and the website, and commit and push them.
#
#   bash bsd_survey/update_site.sh            # pull, rebuild, commit, push
#   NO_PUSH=1 bash bsd_survey/update_site.sh  # same without commit/push
#
# Environment: HOST (default antz9), RUN_DIR (default bsd_survey_run/bsd_survey
# on that host), CODE_COMMIT (hyperellipticmumford commit named in the Sage
# scripts; default 5e069b8, the commit that introduced padic_bsd.py).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
HOST="${HOST:-antz9}"
RUN_DIR="${RUN_DIR:-bsd_survey_run/bsd_survey}"
CODE_COMMIT="${CODE_COMMIT:-5e069b864a}"
cd "$HERE"

for run in results_53bits results_200bits; do
    if ssh "$HOST" "test -d $RUN_DIR/$run"; then
        rsync -a --delete --exclude logs "$HOST:$RUN_DIR/$run/" "$run/"
    fi
done

dbs=()
for run in results_53bits results_200bits; do
    [[ -d "$run" ]] || continue
    db="bsd_results_${run#results_}.json"
    python3 collect.py "$run" "$db"
    dbs+=("$db")
done
python3 site/build_site.py "${dbs[@]}" --code-commit "$CODE_COMMIT"

if [[ -z "${NO_PUSH:-}" ]]; then
    cd "$HERE/.."
    git add bsd_survey docs
    if git diff --cached --quiet; then
        echo "No changes to commit."
    else
        git commit -q -m "Update BSD survey results ($(date -u +%Y-%m-%d\ %H:%M) UTC)"
        git push
    fi
fi
