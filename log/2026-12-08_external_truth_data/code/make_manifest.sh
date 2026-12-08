#!/bin/bash
# 生成 data/external/MANIFEST.tsv：相对路径、字节数、md5、状态（仍在下载的文件标 downloading）
cd "$(dirname "$0")/../../data/external" || exit 1
busy=$(pgrep -u "$USER" -a curl | grep -o '[^ /]*\.\(h5ad\|rds\|tar\.gz\)' | sort -u)
{ printf "path\tbytes\tmd5\tstatus\n"
  find . -type f ! -name MANIFEST.tsv ! -name README.md | sort | while read -r f; do
    b=$(basename "$f")
    if echo "$busy" | grep -qx "$b"; then printf "%s\t%s\t-\tdownloading\n" "${f#./}" "$(stat -c %s "$f")"
    else printf "%s\t%s\t%s\tcomplete\n" "${f#./}" "$(stat -c %s "$f")" "$(md5sum "$f" | cut -d' ' -f1)"; fi
  done; } > MANIFEST.tsv
wc -l MANIFEST.tsv; grep -c downloading MANIFEST.tsv
