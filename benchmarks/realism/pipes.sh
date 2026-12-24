#!/bin/bash
cd $(dirname $0)
./pipe.py hcc rust 1; ./pipe.py hcc rust 8; ./pipe.py dream4 rust 3
./pipe.py dream4 gatk 1; ./pipe.py dream4 gatk 8; ./pipe.py hcc gatk 1; ./pipe.py hcc gatk 8
for n in dream4 hcc; do for k in 1 8; do ./pipecmp.py pipe/$n.gatk.$k pipe/$n.rust.$k; done; ./pipecmp.py pipe/$n.gatk.1 pipe/$n.gatk.8; ./pipecmp.py pipe/$n.rust.1 pipe/$n.rust.8; done
D=/home/user/data; for w in gatk rust; do for k in 1 8; do python3 /home/user/mutect2-rs/scripts/eval_truth.py $D/dream/vcfs/sample_4.vcf pipe/dream4.$w.$k/filtered.vcf --mask $D/dream/masks/mask4.list --pass-only --label dream4_${w}_$k; done; done
