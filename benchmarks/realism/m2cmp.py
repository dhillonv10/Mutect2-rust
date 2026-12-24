#!/usr/bin/env python3
"""m2cmp.py [--threads N] [--timeout S] [--tsv FILE] LABEL TOOL args...
Runs real GATK and mutect2-rs with the same arguments and compares outputs.
'{OUT}' inside args is replaced by out/LABEL.gatk / out/LABEL.rust (for side outputs). -O is added.
"""
import sys, os, subprocess, time, hashlib, re, shlex, gzip
S = os.path.dirname(os.path.abspath(__file__)); OUT = os.environ.get("M2OUT", S + "/out")
JAR = "/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar"
RS = os.environ.get("M2RS", "/home/user/wt/realism/target/release/mutect2-rs")
a = sys.argv[1:]; threads = "4"; timeout = 3600; tsv = S + "/results.tsv"; ext = ".vcf"; javaopts = []; rsextra = []
while a[0].startswith("--"):
    k = a.pop(0)
    if k == "--threads": threads = a.pop(0)
    elif k == "--timeout": timeout = int(a.pop(0))
    elif k == "--tsv": tsv = a.pop(0)
    elif k == "--ext": ext = a.pop(0)
    elif k == "--java": javaopts.append(a.pop(0))
    elif k == "--rs": rsextra.append(a.pop(0))
label, tool, args = a[0], a[1], a[2:]
def sub(tag): return [x.replace("{OUT}", f"{OUT}/{label}.{tag}") for x in args]
def run(cmd, log, to):
    t = time.time()
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=to); rc = p.returncode; o = p.stdout
    except subprocess.TimeoutExpired as e:
        rc = -999; o = (e.stdout or b"") + b"\nTIMEOUT\n"
    open(log, "wb").write(o); return rc, time.time() - t, o.decode("utf8", "replace")
g_out = f"{OUT}/{label}.gatk{ext}"; r_out = f"{OUT}/{label}.rust{ext}"
gcmd = ["java", "-Xmx6g"] + javaopts + ["-jar", JAR, tool] + sub("gatk") + ["-O", g_out]
key = hashlib.sha1(" ".join(gcmd).encode()).hexdigest()
keyf = f"{OUT}/{label}.gatk.key"
if os.path.exists(keyf) and open(keyf).read().split("\n")[0] == key:
    _, grc, gt = open(keyf).read().split("\n")[:3]; grc = int(grc); gt = float(gt); glog = open(f"{OUT}/{label}.gatk.log", errors="replace").read()
else:
    for f in os.listdir(OUT):
        if f.startswith(label + ".gatk"): os.remove(f"{OUT}/{f}")
    grc, gt, glog = run(gcmd, f"{OUT}/{label}.gatk.log", timeout)
    open(keyf, "w").write(f"{key}\n{grc}\n{gt:.1f}\n")
for f in os.listdir(OUT):
    if f.startswith(label + ".rust"): os.remove(f"{OUT}/{f}")
rcmd = [RS, tool] + sub("rust") + ["-O", r_out] + (["--threads", threads] if tool == "Mutect2" else []) + rsextra
rrc, rt, rlog = run(rcmd, f"{OUT}/{label}.rust.log", timeout)
def rd(p):
    if not os.path.exists(p): return None
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rb") as f: return f.read().split(b"\n")
def gerr(log):
    m = re.search(r"A USER ERROR has occurred: (.*)", log) or re.search(r"(Exception[^\n]*)", log) or re.search(r"(TIMEOUT)", log)
    return m.group(1)[:160] if m else "?"
notes = []; status = None; nrec = ""
if "panicked" in rlog or rrc < 0 and rrc != -999: notes.append("RUST PANIC/SIGNAL: " + (re.search(r"panicked at[^\n]*\n?[^\n]*", rlog) or re.search(r"$", "")).group(0)[:200].replace("\n", " "))
if rrc == -999: notes.append("RUST TIMEOUT")
rerr = (re.search(r"error: ([^\n]*)", rlog) or re.search(r"()", "")).group(1)[:200]
if grc != 0 and rrc != 0:
    status = "BOTH_ERROR" if not notes else "ERROR"
    notes.append(f"gatk: {gerr(glog)} | rust: {rerr}")
elif grc == 0 and rrc != 0:
    status = "REJECTED" if ("not supported" in rerr or "unsupported" in rerr) and not notes else "RUST_ERROR"; notes.append("rust: " + rerr)
elif grc != 0:
    status = "GATK_ERROR_RUST_OK"; notes.append("gatk: " + gerr(glog))
else:
    g = rd(g_out); r = rd(r_out)
    if ext == ".tar.gz":
        o = subprocess.run([S + "/sidecmp.py", "tar", g_out, r_out], stdout=subprocess.PIPE).stdout.decode().strip()
        status = "IDENTICAL" if " IDENTICAL" in o else "DIFFERS"; notes.append(o)
    elif g is None or r is None: status = "MISSING_OUTPUT"
    else:
        gb = [l for l in g if not l.startswith(b"##")]; rb = [l for l in r if not l.startswith(b"##")]
        nrec = str(len([l for l in gb if l and not l.startswith(b"#")]))
        if gb == rb: status = "IDENTICAL"
        else:
            nd = sum(1 for x, y in zip(gb, rb) if x != y) + abs(len(gb) - len(rb)); status = f"DIFFERS"; notes.append(f"records differ: ~{nd} lines (gatk {len(gb)}, rust {len(rb)})")
        skip = (b"##GATKCommandLine", b"##Mutect2RsCommandLine", b"##source", b"##filtering_status")
        gh = sorted(l for l in g if l.startswith(b"##") and not l.startswith(skip)); rh = sorted(l for l in r if l.startswith(b"##") and not l.startswith(skip))
        if gh != rh: notes.append(f"header differs ({len(set(gh) ^ set(rh))} lines)")
        for sfx in (".stats", ".filteringStats.tsv"):
            gs, rs_ = g_out + sfx, r_out + sfx
            if os.path.exists(gs) or os.path.exists(rs_):
                if not (os.path.exists(gs) and os.path.exists(rs_)): notes.append(f"{sfx} missing on one side"); status = "DIFFERS" if status == "IDENTICAL" else status
                elif open(gs, "rb").read() != open(rs_, "rb").read(): notes.append(f"{sfx} DIFFERS"); status = "DIFFERS" if status == "IDENTICAL" else status
line = "\t".join([label, tool, status, nrec, f"{gt:.0f}", f"{rt:.1f}", "; ".join(notes), " ".join(shlex.quote(x) for x in args)])
open(tsv, "a").write(line + "\n")
print(f"CMP {label} {status} rec={nrec} gatk={gt:.0f}s rust={rt:.1f}s {'; '.join(notes)}")
