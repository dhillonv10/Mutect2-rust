#!/usr/bin/env python3
"""timecmd.py <label> <cmd...>: run, print wall/user/sys seconds and peak RSS (MB) to stderr as one TSV line"""
import sys, time, subprocess, resource
label=sys.argv[1]; t=time.time(); rc=subprocess.call(sys.argv[2:]); w=time.time()-t
r=resource.getrusage(resource.RUSAGE_CHILDREN)
sys.stderr.write(f"TIMING\t{label}\twall={w:.2f}\tuser={r.ru_utime:.2f}\tsys={r.ru_stime:.2f}\tmaxrss_mb={r.ru_maxrss/1024:.0f}\trc={rc}\n"); sys.exit(rc)
