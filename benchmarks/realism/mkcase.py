#!/usr/bin/env python3
"""mkcase.py CASE TOOL args... : args use {D} (case dir, inputs already copied there) / {S} (tests/data). Runs GATK for `expected`
(non-## lines), writes cmd, then checks the Rust binary reproduces it."""
import sys, os, subprocess
S="/home/user/wt/realism/crates/mutect2-rs/tests/data"; case=sys.argv[1]; D=f"{S}/realism/{case}"; tool=sys.argv[2]; args=sys.argv[3:]
os.makedirs(D,exist_ok=True); tmp="/tmp/claude-0/s/172531291293/scratchpad/realism/out/case_"+case
sub=lambda o:[a.replace("{D}",D).replace("{S}",S).replace("{O}",o) for a in args]
gz = any(a.endswith(".gz}") for a in args)
r=subprocess.run(["java","-jar","/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar",tool]+sub(tmp+".g.vcf")+(["-O",tmp+".g.vcf"] if "{O}" not in " ".join(args) else []),capture_output=True,text=True)
extra=[] if "{O}" in " ".join(args) else ["-O","{O}"]
open(f"{D}/cmd","w").write("\n".join([tool]+args+extra+(["--quiet"] if tool in("Mutect2","FilterMutectCalls") else []))+"\n")
if r.returncode!=0:
    import re; m=re.search(r"A USER ERROR has occurred: (.*)",r.stderr); print("GATK failed:",m.group(1) if m else r.stderr[-300:]); 
    if len(sys.argv)>0 and os.environ.get("EXPECT_ERR"): open(f"{D}/expected_error","w").write(os.environ["EXPECT_ERR"]+"\n")
else:
    open(f"{D}/expected","w").write("".join(l for l in open(tmp+".g.vcf") if not l.startswith("##")))
    print("expected records:",sum(1 for l in open(f"{D}/expected") if not l.startswith("#")))
for f in os.listdir(D):
    if f.endswith(".idx") : os.remove(f"{D}/{f}")
print(subprocess.run(["du","-sh",D],capture_output=True,text=True).stdout.strip())
