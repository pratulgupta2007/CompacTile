#!/usr/bin/env python3
"""Run a command in its own process group with a strict process-tree RSS cap (GiB)
and wall-clock timeout (seconds), preventing swap thrashing on 62 GiB bare-metal hosts.
Writes peak RSS (KiB) to --rss-out and exits:
  0   = command succeeded
  137 = killed due to RSS cap (>max-rss-gib)
  124 = killed due to wall timeout
  rc  = command's own non-zero exit code
"""
import argparse, os, signal, subprocess as sp, sys, time

def tree_rss_kb(pgid: int) -> int:
    total = 0
    try:
        for ent in os.scandir("/proc"):
            if not ent.name.isdigit():
                continue
            try:
                with open(f"/proc/{ent.name}/stat", "r") as f:
                    st = f.read()
                rp = st.rfind(")")
                if rp < 0:
                    continue
                fields = st[rp + 2:].split()
                if len(fields) < 3:
                    continue
                pgrp = int(fields[2])
                if pgrp != pgid:
                    continue
                with open(f"/proc/{ent.name}/status", "r") as f:
                    for ln in f:
                        if ln.startswith("VmRSS:") or ln.startswith("VmSwap:"):
                            total += int(ln.split()[1])
            except (FileNotFoundError, ProcessLookupError, PermissionError, ValueError):
                continue
    except Exception:
        pass
    return total

def kill_pg(pgid: int):
    try:
        os.killpg(pgid, signal.SIGTERM)
    except ProcessLookupError:
        return
    time.sleep(2.0)
    try:
        os.killpg(pgid, signal.SIGKILL)
    except ProcessLookupError:
        pass

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-rss-gib", type=float, default=58.0)
    ap.add_argument("--timeout-s", type=float, default=21600.0)
    ap.add_argument("--rss-out", required=True)
    ap.add_argument("cmd", nargs=argparse.REMAINDER)
    args = ap.parse_args()
    cmd = args.cmd
    if cmd and cmd[0] == "--":
        cmd = cmd[1:]
    if not cmd:
        sys.exit(2)

    max_kb = int(args.max_rss_gib * 1024 * 1024)
    t0 = time.monotonic()
    p = sp.Popen(cmd, start_new_session=True)
    pgid = p.pid
    peak_kb = 0
    reason = None

    while True:
        rc = p.poll()
        cur = tree_rss_kb(pgid)
        if cur > peak_kb:
            peak_kb = cur
        if rc is not None:
            break
        if peak_kb > max_kb:
            reason = "OOM"
            kill_pg(pgid)
            p.wait()
            break
        if (time.monotonic() - t0) > args.timeout_s:
            reason = "TIMEOUT"
            kill_pg(pgid)
            p.wait()
            break
        time.sleep(0.5)

    wall = time.monotonic() - t0
    with open(args.rss_out, "w") as f:
        f.write(f"{peak_kb}\n")

    if reason == "OOM":
        print(f"WATCHDOG_OOM max_rss_gib={args.max_rss_gib} peak_rss_kb={peak_kb} wall_s={wall:.2f}", flush=True)
        sys.exit(137)
    if reason == "TIMEOUT":
        print(f"WATCHDOG_TIMEOUT timeout_s={args.timeout_s} peak_rss_kb={peak_kb} wall_s={wall:.2f}", flush=True)
        sys.exit(124)
    print(f"WATCHDOG_DONE rc={rc} peak_rss_kb={peak_kb} wall_s={wall:.2f}", flush=True)
    sys.exit(rc)

if __name__ == "__main__":
    main()
