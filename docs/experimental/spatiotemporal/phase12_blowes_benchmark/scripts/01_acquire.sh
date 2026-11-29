#!/bin/sh
# Sources for the Blowes et al. (2024) benchmark. Raw clones live outside the repository ($ST12_DIR) and are never committed.
# The Zenodo archive (10.5281/zenodo.10460999) returned HTTP 403 ("unusual traffic") to scripted requests and was not used; the GitHub repositories
# it archives were used instead, at the release tags named by the authors' repositories.
set -e
D=${ST12_DIR:?set ST12_DIR}; mkdir -p "$D"; cd "$D"
[ -d WBC ] || git clone -q --depth 1 https://github.com/sablowes/WhittakerBetaChange.git WBC
[ -d MS ]  || git clone -q --depth 1 https://github.com/chase-lab/metacommunity_surveys.git MS
[ -d CC ]  || git clone -q --depth 1 https://github.com/chase-lab/checklist_change.git CC
[ -d HR ]  || git clone -q --depth 1 https://github.com/chase-lab/homogenisation-richness.git HR
(cd MS && git fetch -q --depth 1 origin 'refs/tags/*:refs/tags/*' && git checkout -q v2.5-Blowes_etal_Science_Advances)
(cd CC && git fetch -q --depth 1 origin 'refs/tags/*:refs/tags/*' && git checkout -q v1.2)
(cd HR && git fetch -q --depth 1 origin 'refs/tags/*:refs/tags/*' && git checkout -q v1.1-Blowes_etal_Science_Advances)
for r in WBC MS CC HR; do (cd $r && printf "%s %s %s\n" "$r" "$(git rev-parse HEAD)" "$(git log -1 --format=%ad)"); done
