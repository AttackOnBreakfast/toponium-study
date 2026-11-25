#!/bin/bash
# Stage 7: the toponium K-factors (runs 7 and 8, results/6_tfactors/toponium_kfactors_mtscan_{13,8}TeV/)
# written into the CTEQ-TEA top-pair PineAPPL grids (MATRIX NNLO, orders as^2..as^4), with the pineappl CLI.
#
#   sigma_bin(with toponium) = K_bin x sigma_bin(SM)     (README of the K-factor packages, "How to use")
#
# For every m_t in {170, 171.25, 172.5, 173.75, 175} and every dataset grid (the -INTEGRATED grids are skipped):
#   grids     1. K_bin from mt_<m_t>/<dataset>.csv, column K, in the CSV's bin order;
#             2. check: number of K values = number of grid bins (`pineappl read --bins`);
#             3. `pineappl write --scale-by-bin=K_0,K_1,...` -> grids/topo/<m_t>/<dataset>.pineappl.lz4.
#             --scale-by-bin multiplies every order and channel of bin i by K_i.
#   convolve  `pineappl convolve` of the SM grid and of the scaled grid with PDF (default CT25NNLO, its own alpha_s),
#             all orders, central scales -> results/7_pineappl/<PDF>/<m_t>/<dataset>.csv:
#             bin edges (names as the K-factor CSV), sigma_SM, sigma_topo (grid units, e.g. pb/GeV), ratio = sigma_topo/sigma_SM,
#             K (the CSV's value; ratio must reproduce it) + summary.txt (bins with K != 1).
# The bin edges of all 50 grids were checked against the CSVs (identical, incl. the 2D |y_t| x pT_t order).
#
# Inputs: grids/top_grids/<m_t>/ (copied from /mnt/research/CTEQ-TEA/top_grids on the MSU HPCC; gitignored).
# Run from toponium_study/:
#   bash 7_pineappl_kfactors.sh                    grids, then convolve with CT25NNLO (~2 + ~4 min; ~7 GB of grids written)
#   bash 7_pineappl_kfactors.sh grids              scaled grids only
#   bash 7_pineappl_kfactors.sh convolve [PDF]     predictions only (LHAPDF name; CT25NNLO is found via
#                                                  ~/Library/Application Support/managed-lhapdf.toml, lhapdf_data_path_read)
#   KSET=matched bash 7_pineappl_kfactors.sh       the same with M. Yanez Reyes' K' matched to NNLO (note v2), written as CSVs by
#                                                  7_matched_kprime.py -> grids/topo_matched/, results/7_pineappl/<PDF>_matched/
set -euo pipefail
cd "$(dirname "$0")"

IN=grids/top_grids
OUT=grids/topo
KF=results/6_tfactors
MASSES="170 171.25 172.5 173.75 175"
WHAT=${1:-all}
PDF=${2:-CT25NNLO}
KSET=${KSET:-lo}          # lo: our K (runs 7, 8); matched: K' of results/7_pineappl/kprime_matched/
TAG=
if [[ $KSET == matched ]]; then
    KF=results/7_pineappl/kprime_matched
    OUT=grids/topo_matched
    TAG=_matched
fi

kcsv() {   # kcsv M DATASET: the K-factor CSV of dataset DATASET at m_t = M
    local tev=13TeV
    [[ $2 == *_8TEV_* ]] && tev=8TeV
    if [[ $KSET == matched ]]; then
        echo "$KF/$tev/mt_$(printf '%.2f' "$1")/$2.csv"
    else
        echo "$KF/toponium_kfactors_mtscan_$tev/mt_$(printf '%.2f' "$1")/$2.csv"
    fi
}

kcol() {   # kcol CSV: column K, comma-separated (comment lines start with #; first other line is the header)
    awk -F, '/^#/ {next} !h {for (i = 1; i <= NF; i++) if ($i == "K") c = i; h = 1; next} {print $c}' "$1" | paste -sd, -
}

datasets() {   # datasets M: the non-INTEGRATED dataset names at m_t = M
    for g in "$IN/$1"/*.pineappl.lz4; do
        ds=$(basename "$g" .pineappl.lz4)
        [[ $ds == *-INTEGRATED ]] || echo "$ds"
    done
}

grids() {
    for m in $MASSES; do
        mkdir -p "$OUT/$m"
        for ds in $(datasets "$m"); do
            g="$IN/$m/$ds.pineappl.lz4"
            csv=$(kcsv "$m" "$ds")
            k=$(kcol "$csv")
            nk=$(tr ',' '\n' <<< "$k" | wc -l | tr -d ' ')
            nb=$(pineappl read --bins "$g" | tail -n +3 | grep -c .)
            if [[ $nk != "$nb" ]]; then
                echo "ERROR: $m $ds: $nk K values in $csv, $nb bins in $g" >&2
                exit 1
            fi
            pineappl write --scale-by-bin="$k" "$g" "$OUT/$m/$ds.pineappl.lz4"
            printf '%-7s %-36s %2d bins  K = %s\n' "$m" "$ds" "$nb" "$k"
        done
    done
    echo "-> $OUT/<m_t>/<dataset>.pineappl.lz4"
}

values() {   # values: the prediction per bin from `pineappl convolve` output on stdin (3 header lines, value last)
    tail -n +4 | awk 'NF {print $NF}'
}

convolve() {
    local res=results/7_pineappl/$PDF$TAG
    local sum=$res/summary.txt
    mkdir -p "$res"
    {
        echo "STAGE 7: SM and SM x K (toponium) from the CTEQ-TEA PineAPPL grids, pineappl convolve with $PDF (member 0, its alpha_s),"
        echo "all orders (as^2..as^4), central scales. sigma in the grid's units (differential, per bin width). ratio = topo/SM."
        echo "Bins with K != 1 only; all bins in <m_t>/<dataset>.csv."
    } > "$sum"
    for m in $MASSES; do
        mkdir -p "$res/$m"
        printf '\nm_t = %s GeV\n' "$m" >> "$sum"
        for ds in $(datasets "$m"); do
            csv=$(kcsv "$m" "$ds")
            sm=$(pineappl convolve "$IN/$m/$ds.pineappl.lz4" "$PDF")
            topo=$(pineappl convolve "$OUT/$m/$ds.pineappl.lz4" "$PDF")
            unit=$(sed -n 2p <<< "$sm" | awk '{print $NF}' | tr -d '[]')
            out="$res/$m/$ds.csv"
            {
                echo "# $ds, m_t = $m GeV: pineappl convolve with $PDF, all orders, central scales; sigma in $unit"
                echo "# sigma_SM: $IN/$m/$ds.pineappl.lz4; sigma_topo: $OUT/$m/$ds.pineappl.lz4 (= SM x K, K from $csv)"
                # edge columns and K from the K-factor CSV, SM and topo from the two convolutions, side by side
                paste -d, \
                    <(awk -F, '/^#/ {next} !h {for (i = 1; i <= NF; i++) if ($i ~ /_(lo|hi)$/) e[++n] = i; h = 1}
                               {s = $e[1]; for (j = 2; j <= n; j++) s = s "," $e[j]; print s}' "$csv") \
                    <(echo sigma_SM; values <<< "$sm") \
                    <(echo sigma_topo; values <<< "$topo") \
                    <(echo K; kcol "$csv" | tr ',' '\n') |
                awk -F, -v OFS=, 'NR == 1 {$(NF + 1) = $NF; $(NF - 1) = "ratio"; print; next}
                                  {k = $NF; $NF = sprintf("%.6f", $(NF - 1) / $(NF - 2)); $(NF + 1) = k; print}'
            } > "$out"
            # summary: the bins where K != 1, and the largest |ratio - K| of the file
            awk -F, -v ds="$ds" -v u="$unit" '/^#/ || NR == 3 {next}
                {d = $NF - $(NF - 1); if (d < 0) d = -d; if (d > dmax) dmax = d}
                $NF != 1 {printf "  %-36s bin %-22s SM %.6g  topo %.6g %s  ratio %s  (K %s)\n", ds,
                          (NF == 6 ? $1 "-" $2 : $1 "-" $2 " x " $3 "-" $4), $(NF - 3), $(NF - 2), u, $(NF - 1), $NF}
                END {if (dmax > 5e-5) printf "  %-36s ** max |ratio - K| = %.2g **\n", ds, dmax}' "$out" >> "$sum"
            echo "$m $ds -> $out"
        done
    done
    echo "-> $res/<m_t>/<dataset>.csv, $sum"
}

case $WHAT in
    all) grids; convolve ;;
    grids) grids ;;
    convolve) convolve ;;
    *) echo "usage: bash 7_pineappl_kfactors.sh [all | grids | convolve [PDF]]" >&2; exit 1 ;;
esac
