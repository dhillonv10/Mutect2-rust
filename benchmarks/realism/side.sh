#!/bin/bash
# side.sh LABEL kind suffix : compare out/LABEL.gatk<suffix> vs out/LABEL.rust<suffix>, append to results.tsv
cd $(dirname $0); r=$(./sidecmp.py $2 out/$1.gatk$3 out/$1.rust$3 2>&1 | tail -1); echo "  $1$3: $r"; printf "%s\tside:%s\t%s\t\t\t\t%s\t%s\n" "$1" "$2" "$(echo $r | grep -q -E 'IDENTICAL \(|IDENTICAL$' && ! echo $r | grep -q HEADER && echo IDENTICAL || echo DIFFERS)" "$r" "$3" >> results.tsv
