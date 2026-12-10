#!/bin/bash
# Cook & Vanderhyden 2020 (GSE147405)：整个 suppl 目录打成一个 tar，避免占用 76 个 inode
out=data/external/perturb_g3/cook2020_emt_GSE147405
base=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE147nnn/GSE147405/suppl/
tmp=$(mktemp -d -p /tmp cook.XXXX)
curl -s "$base" | grep -o 'href="GSE147405_[^"]*"' | sed 's/href="//;s/"//' > "$tmp/files.txt"
( cd "$tmp" && xargs -P 4 -I{} curl -sS --retry 5 -O "$base{}" < files.txt && for f in GSE147405_*.gz; do gzip -t "$f" || echo "BAD $f"; done )
n=$(ls "$tmp"/GSE147405_* | wc -l); tar -cf "$out/GSE147405_suppl.tar" -C "$tmp" . && echo "OK cook2020 files=$n" ; rm -r "$tmp"
