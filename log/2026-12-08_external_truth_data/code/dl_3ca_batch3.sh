#!/bin/bash
# 下载 3CA 第三批（原文给出恶性细胞状态签名的 16 个数据集），保留 tar.gz，不解压
out=data/external/literature_g4/3ca_tar
while read -r u; do
  n=$(echo "$u" | grep -o '[^/]*tar.gz')
  if [ -s "$out/$n" ] && gzip -t "$out/$n" 2>/dev/null; then echo "OK_EXISTS $n"; continue; fi
  curl -sS -L --retry 5 --retry-delay 10 -o "$out/$n" "$u" && gzip -t "$out/$n" && echo "OK $n $(stat -c %s "$out/$n")" || echo "FAIL $n"
done < code/ext_data/3ca_batch3_links.txt
