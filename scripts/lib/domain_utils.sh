#!/usr/bin/env bash
count_domains() {
    local PFAM="$1" PF_RE="$2" IEC="$3" PC="$4" FC="$5" TC="$6" OUT_PREFIX="$7"
    local EVD_DIR=$(dirname "$OUT_PREFIX")/evidence
    mkdir -p "$EVD_DIR"
    awk -F'\t' -v re="$PF_RE" -v IEC="$IEC" -v PC="$PC" -v FC="$FC" -v TC="$TC" '
    BEGIN{OFS="\t"} {
        gsub(/\r/,"",$0); ie=$(IEC)+0
        if(ie <= 1e-5 && $2 ~ re){
            id=$(PC); gsub(/\r/,"",id); s=$(FC)+0; e=$(TC)+0
            if(s>e){t=s;s=e;e=t}
            print id, s, e, ie, $2
        }
    }' "$PFAM" | LC_ALL=C sort -k1,1 -k2,2n > "${OUT_PREFIX}_hits.tmp"
    awk 'BEGIN{OFS="\t"} {
        id=$1; s=$2; e=$3
        if(id!=cur && cur!=""){ print cur, seg, min_from, max_to }
        if(id!=cur){ cur=id; seg=1; min_from=s; max_to=e; me=e }
        else { if(s <= me+10){ if(e>me) me=e } else { seg++; me=e }; if(s<min_from) min_from=s; if(e>max_to) max_to=e }
    } END{ if(cur!="") print cur, seg, min_from, max_to }' "${OUT_PREFIX}_hits.tmp" > "${OUT_PREFIX}_repeat_counts.tsv"
    rm "${OUT_PREFIX}_hits.tmp"
}
