#!/usr/bin/env bash
# Reproduce the p-adic BSD check for 819-bsd_new_p7 (200 bits).
# Original run: 2026-12-11T17:04:45+00:00 on Sage SageMath version 10.6, Release Date: 2025-03-31, Magma 2.27.7.
# Requires: SageMath (10.6 was used), Magma, git, curl, and a C compiler for darmonpoints.
set -euo pipefail
WORK=${WORK:-$PWD/bsd_reproduce}
mkdir -p "$WORK" && cd "$WORK"

# 1. darmonpoints
[ -d darmonpoints ] || git clone https://github.com/mmasdeu/darmonpoints.git
git -C darmonpoints checkout d8477ea940f67c1f817cefe04508f5c93d24c589
(cd darmonpoints && sage -pip install --no-build-isolation -e . >/dev/null)

# 2. The exact code files of the published run (published on the site by hash)
mkdir -p hyperellipticmumford/bsd_survey
curl -fsSL https://mmasdeu.github.io/hyperellipticmumford/code/f2f8089d43d7494dab45bc575edb2622c965a1050e59984da394835657eeb479/discontinuous_groups.py -o hyperellipticmumford/discontinuous_groups.py
curl -fsSL https://mmasdeu.github.io/hyperellipticmumford/code/d867d8dd683ec01351971f90d4a3e0997980d206decce47dffd22c8fd017a15c/padic_lseries_rational.py -o hyperellipticmumford/bsd_survey/padic_lseries_rational.py
curl -fsSL https://mmasdeu.github.io/hyperellipticmumford/code/895efbf2e4822080e9386adb8b636d29383434d9a94b8101f45988e13c9c355a/run_case.sage -o hyperellipticmumford/bsd_survey/run_case.sage
export PYTHONPATH="$WORK/hyperellipticmumford:$WORK/darmonpoints"

# Check that the code is the one that produced the published result
cd hyperellipticmumford
echo "f2f8089d43d7494dab45bc575edb2622c965a1050e59984da394835657eeb479  discontinuous_groups.py" | sha256sum -c - || echo "WARNING: discontinuous_groups.py differs from the published run"
echo "d867d8dd683ec01351971f90d4a3e0997980d206decce47dffd22c8fd017a15c  bsd_survey/padic_lseries_rational.py" | sha256sum -c - || echo "WARNING: bsd_survey/padic_lseries_rational.py differs from the published run"
echo "895efbf2e4822080e9386adb8b636d29383434d9a94b8101f45988e13c9c355a  bsd_survey/run_case.sage" | sha256sum -c - || echo "WARNING: bsd_survey/run_case.sage differs from the published run"

# 3. The test case
cd bsd_survey
cat > case_819-bsd_new_p7.json <<'EOF'
{
 "id": "819-bsd_new_p7",
 "label": null,
 "isogeny_class": null,
 "source": "Tests/bsd_new.sage (newform 819.2.a.h)",
 "p": 7,
 "N": 819,
 "conductor": 670761,
 "eqn": [
  [
   108,
   72,
   165,
   30,
   75,
   -18,
   9
  ],
  []
 ],
 "end_alg": "RM",
 "mw_rank": 2,
 "torsion_order": 4,
 "tamagawa_product": 512,
 "analytic_sha": 1,
 "bad_lfactor_p": [
  1,
  -2,
  1
 ],
 "lmfdb_url": null
}
EOF

# 4. Run
sage --preparse run_case.sage
sage -python run_case.sage.py case_819-bsd_new_p7.json result_819-bsd_new_p7_200bits.json --bits 200 --seed 0
echo "Result written to $PWD/result_819-bsd_new_p7_200bits.json"
