#!/bin/bash
# fetch_lfs.sh <relative path under src/test/resources/large> ... ; verifies sha256 against the LFS pointer
B=https://media.githubusercontent.com/media/broadinstitute/gatk/4.6.1.0/src/test/resources/large
P=/home/user/ref/gatk-src/src/test/resources/large
D=/home/user/data/extra/gatk-lfs
for f in "$@"; do
  mkdir -p $D/$(dirname $f)
  if head -c 20 $P/$f | grep -q "version https"; then
    oid=$(grep -a oid $P/$f | sed 's/.*sha256://')
    [ -s $D/$f ] && [ "$(sha256sum $D/$f | cut -d' ' -f1)" = "$oid" ] && { echo "have $f"; continue; }
    curl -sS -f -m 1800 --retry 3 -o $D/$f $B/$f || { echo "FAIL $f"; continue; }
    [ "$(sha256sum $D/$f | cut -d' ' -f1)" = "$oid" ] && echo "ok $f" || echo "SHA-MISMATCH $f"
  else cp $P/$f $D/$f; echo "copied(not lfs) $f"; fi
done
