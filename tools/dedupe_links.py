#!/usr/bin/env python3
"""Replace byte-identical duplicate files with hard links (resource audit 2026-12-01).

Why: verify.py used to copy every 12 km product into data/verification/<cycle>/,
and test archives did the same, so ~0.7 TB of the server tree is the same bytes
stored twice. A hard link keeps every path readable with the same content and
frees the duplicate's blocks. Nothing is deleted in content terms.

Two stages, stdlib only, safe to stop at any point and rerun:

  scan   read-only. Groups files >= --min-mb by size, hashes every member of a
         group of 2+ (sha256), and writes a manifest of identical groups to
         --state/manifest.jsonl. Hashes are cached in --state/hashes.jsonl so a
         rerun resumes.
  apply  for each manifest group, keeps one original (production tensors_*
         first, then scratch, then other) and replaces each duplicate by a
         link: os.link(original, tmp in the duplicate's folder), then
         os.replace(tmp, duplicate). Before each replacement it re-checks that
         size, mtime and inode of both files are what the scan hashed;
         otherwise that file is skipped. Every replacement is logged to
         --state/applied.csv (path, original, bytes, sha256).

Both stages pause while a cron cycle (tools/cam_cycle.sh or tools/daily.sh)
runs or when the next :45 cycle start (01:45/07:45/13:45/19:45 UTC) is less
than --guard-min away, and resume afterwards. Run under nice -n 19 ionice -c3.

Undo for one path: cp --remove-destination <original> <path> (makes a copy again).
"""
import argparse
import csv
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timedelta, timezone

CYCLE_STARTS = [(1, 45), (7, 45), (13, 45), (19, 45)]


def minutes_to_next_cycle(now=None):
    now = now or datetime.now(timezone.utc)
    best = None
    for d in (0, 1):
        for h, m in CYCLE_STARTS:
            t = (now + timedelta(days=d)).replace(hour=h, minute=m, second=0, microsecond=0)
            if t > now and (best is None or t < best):
                best = t
    return (best - now).total_seconds() / 60.0


def cycle_running():
    for pat in ("tools/cam_cycle.sh", "tools/daily.sh"):
        r = subprocess.run(["pgrep", "-f", pat], capture_output=True, text=True)
        if r.stdout.strip():
            return True
    return False


def wait_for_window(guard_min, log):
    if guard_min < 0:                      # --no-guard (self-tests on tiny trees only)
        return
    while True:
        busy = cycle_running()
        left = minutes_to_next_cycle()
        if not busy and left >= guard_min:
            return
        log(f"pause: cycle running={busy}, next cycle in {left:.0f} min")
        time.sleep(300)


def file_key(path):
    st = os.stat(path)
    return {"size": st.st_size, "mtime_ns": st.st_mtime_ns, "ino": st.st_ino, "dev": st.st_dev}


def sha256_of(path, bufsize=8 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(bufsize)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def preference(path, root):
    rel = os.path.relpath(path, root)
    if rel.startswith("data/tensors_"):
        return (0, rel)
    if rel.startswith("scratch/"):
        return (1, rel)
    return (2, rel)


def collect(root, tops, min_bytes, min_age_s):
    now = time.time()
    by = defaultdict(list)
    for top in tops:
        for dp, dn, fn in os.walk(os.path.join(root, top)):
            for name in fn:
                if name.startswith(".") and ".tmp" in name:
                    continue
                p = os.path.join(dp, name)
                try:
                    st = os.lstat(p)
                except OSError:
                    continue
                if not os.path.isfile(p) or os.path.islink(p):
                    continue
                if st.st_size < min_bytes or now - st.st_mtime < min_age_s:
                    continue
                by[(st.st_dev, st.st_size)].append(p)
    return {k: v for k, v in by.items() if len(v) > 1}


def cmd_scan(a, log):
    os.makedirs(a.state, exist_ok=True)
    cache_p = os.path.join(a.state, "hashes.jsonl")
    cache = {}
    if os.path.exists(cache_p):
        for line in open(cache_p):
            r = json.loads(line)
            cache[r["path"]] = r
    groups = collect(a.root, a.tops, a.min_mb * 1e6, a.min_age_h * 3600)
    todo = sum(len(v) for v in groups.values())
    gb = sum(len(v) * k[1] for k, v in groups.items()) / 1e9
    log(f"scan: {len(groups)} same-size groups, {todo} files, {gb:.0f} GB to hash")
    done_b = 0
    t0 = time.time()
    with open(cache_p, "a") as cf:
        for (dev, size), paths in sorted(groups.items(), key=lambda kv: -kv[0][1]):
            for p in paths:
                try:
                    key = file_key(p)
                except FileNotFoundError:          # removed since the listing (e.g. map retention)
                    continue
                c = cache.get(p)
                if c and all(c[k] == key[k] for k in ("size", "mtime_ns", "ino")):
                    continue
                if any(c2 and c2["ino"] == key["ino"] for c2 in (cache.get(q) for q in paths if q != p)):
                    # already a link of a hashed member: same inode, no need to read it again
                    other = next(cache[q] for q in paths if q != p and cache.get(q) and cache[q]["ino"] == key["ino"])
                    rec = dict(key, path=p, sha256=other["sha256"])
                else:
                    wait_for_window(a.guard_min, log)
                    try:
                        rec = dict(key, path=p, sha256=sha256_of(p))
                    except FileNotFoundError:
                        continue
                    done_b += size
                cache[p] = rec
                cf.write(json.dumps(rec) + "\n")
                cf.flush()
            if done_b and time.time() - t0 > 60:
                log(f"scan: hashed {done_b/1e9:.0f} GB, {done_b/1e6/(time.time()-t0):.0f} MB/s")
                t0, done_b = time.time(), 0
    man = []
    saving = 0
    for (dev, size), paths in groups.items():
        by_sha = defaultdict(list)
        for p in paths:
            if p in cache:
                by_sha[cache[p]["sha256"]].append(p)
        for sha, ps in by_sha.items():
            inodes = {cache[p]["ino"] for p in ps}
            if len(inodes) < 2:
                continue
            ps = sorted(ps, key=lambda p: preference(p, a.root))
            man.append({"sha256": sha, "size": size, "original": ps[0], "duplicates": ps[1:]})
            saving += size * (len(inodes) - 1)
    with open(os.path.join(a.state, "manifest.jsonl"), "w") as mf:
        for m in man:
            mf.write(json.dumps(m) + "\n")
    ndup = sum(len(m["duplicates"]) for m in man)
    log(f"scan done: {len(man)} identical groups, {ndup} duplicate paths, {saving/1e9:.1f} GB reclaimable")
    by_top = defaultdict(lambda: [0, 0])
    for m in man:
        orig_ino = cache[m["original"]]["ino"]
        for p in m["duplicates"]:
            if cache[p]["ino"] == orig_ino:
                continue
            top = "/".join(os.path.relpath(p, a.root).split("/")[:2])
            by_top[top][0] += 1
            by_top[top][1] += m["size"]
    for top, (n, b) in sorted(by_top.items(), key=lambda kv: -kv[1][1]):
        log(f"  {top:32s} {n:5d} files {b/1e9:7.1f} GB")


def cmd_apply(a, log):
    cache = {}
    for line in open(os.path.join(a.state, "hashes.jsonl")):
        r = json.loads(line)
        cache[r["path"]] = r
    out_p = os.path.join(a.state, "applied.csv")
    new = not os.path.exists(out_p)
    freed = n_ok = n_skip = 0
    with open(out_p, "a", newline="") as of:
        w = csv.writer(of)
        if new:
            w.writerow(["utc", "path", "original", "bytes", "sha256"])
        for line in open(os.path.join(a.state, "manifest.jsonl")):
            m = json.loads(line)
            o = m["original"]
            try:
                ko = file_key(o)
            except OSError:
                n_skip += len(m["duplicates"]); continue
            co = cache.get(o)
            if not co or any(co[k] != ko[k] for k in ("size", "mtime_ns", "ino")):
                log(f"skip group (original changed since scan): {o}")
                n_skip += len(m["duplicates"]); continue
            for p in m["duplicates"]:
                try:
                    kp = file_key(p)
                except OSError:
                    n_skip += 1; continue
                cp = cache.get(p)
                if kp["ino"] == ko["ino"]:
                    continue                      # already linked
                if (not cp or any(cp[k] != kp[k] for k in ("size", "mtime_ns", "ino"))
                        or cp["sha256"] != m["sha256"] or kp["dev"] != ko["dev"]):
                    log(f"skip (changed since scan): {p}"); n_skip += 1; continue
                if a.dry_run:
                    freed += m["size"]; n_ok += 1; continue
                wait_for_window(a.guard_min, log)
                tmp = os.path.join(os.path.dirname(p), f".{os.path.basename(p)}.lnk{os.getpid()}")
                try:
                    os.link(o, tmp)
                    os.replace(tmp, p)
                except OSError as e:
                    log(f"skip ({e}): {p}"); n_skip += 1
                    if os.path.exists(tmp):
                        os.unlink(tmp)
                    continue
                w.writerow([datetime.now(timezone.utc).strftime("%FT%TZ"),
                            os.path.relpath(p, a.root), os.path.relpath(o, a.root), m["size"], m["sha256"]])
                of.flush()
                freed += m["size"]; n_ok += 1
    verb = "would link" if a.dry_run else "linked"
    log(f"apply done: {verb} {n_ok} paths, {freed/1e9:.1f} GB, skipped {n_skip}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["scan", "apply"])
    ap.add_argument("--root", default="/data5/pierce/AINWP")
    ap.add_argument("--tops", nargs="+", default=["data", "scratch"])
    ap.add_argument("--state", default="/data5/pierce/AINWP/scratch/ra/dedupe")
    ap.add_argument("--min-mb", type=float, default=20)
    ap.add_argument("--min-age-h", type=float, default=48, help="skip files modified more recently")
    ap.add_argument("--guard-min", type=float, default=20)
    ap.add_argument("--dry-run", action="store_true", help="apply: report only")
    ap.add_argument("--no-guard", action="store_true",
                    help="do not wait for cron cycles (self-tests on tiny trees only)")
    a = ap.parse_args()
    if a.no_guard:
        a.guard_min = -1
    os.makedirs(a.state, exist_ok=True)
    logf = open(os.path.join(a.state, f"{a.stage}.log"), "a")

    def log(msg):
        line = f"{datetime.now(timezone.utc):%FT%TZ} {msg}"
        print(line, flush=True)
        logf.write(line + "\n"); logf.flush()

    (cmd_scan if a.stage == "scan" else cmd_apply)(a, log)


if __name__ == "__main__":
    sys.exit(main())
