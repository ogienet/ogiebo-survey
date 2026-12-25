#!/bin/bash
# which VizieR catalogues deal with planets, eclipsing binaries or transits
S=https://vizier.cfa.harvard.edu/viz-bin/asu-tsv
for w in "transit planet candidates" "eclipsing binaries TESS" "TESS planet candidates" "exoplanet candidates false positives" "eclipsing binaries ZTF" "detached eclipsing" "transiting exoplanets survey" "white dwarf brown dwarf eclipsing"; do timeout 120 curl -s -G "$S" --data-urlencode "-words=$w" --data-urlencode "-meta" --data-urlencode "-meta.max=300" | grep -E "^#Name|^#Title" | paste - - ; done | sort -u > work/vizcats.txt; wc -l work/vizcats.txt
