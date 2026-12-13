"""One shared transduction read gather for the flanked families' concurrent steps.

L1's and SVA's transduction steps gather reads over almost the same windows. When the
driver runs both steps at the same time (the one-wave concurrent chain), it sets
RENDEZVOUS_ENV to a fresh directory and the number of flanked steps. Each step, where it
would run its own `xtea_scan --td-sites` gather, registers its site list and output paths
there instead; the step that completes the set runs ONE `xtea_scan --td-manifest` decode for
every registered family, with the threads of all of them, and the others wait for their two
output files. The manifest gather writes the same bytes as each family's own gather.

Every way the set can fail to complete falls back to the step's own gather, so the outputs
never depend on it:
  - a step with no sites registers as absent and gathers alone (an empty gather);
  - a step whose partner has not arrived after WAIT_ENV seconds (default 30) withdraws and
    gathers alone; a partner arriving later then finds itself the only one left;
  - a shared gather that fails, or whose process died, leaves each waiting step to gather
    alone.
The protocol's state is a set of files changed only under an flock on DIR/lock, so it needs
fcntl (Linux, macOS); without it every step gathers alone.
"""
import json
import os
import subprocess
import sys
import time

RENDEZVOUS_ENV = "XTEA_TD_RENDEZVOUS"        # JSON {"dir": ..., "n": number of steps}
WAIT_ENV = "XTEA_TD_RENDEZVOUS_WAIT"
POLL_S = 0.05

try:
    import fcntl
except ImportError:  # Windows: no shared gather
    fcntl = None


def spec_from_env():
    """(dir, n) when the driver asked for a shared gather, else None."""
    s = os.environ.get(RENDEZVOUS_ENV, "")
    if not s or fcntl is None:
        return None
    try:
        d = json.loads(s)
        return str(d["dir"]), int(d["n"])
    except (ValueError, KeyError, TypeError):
        return None


class _Lock(object):
    def __init__(self, sf):
        self.sf = sf

    def __enter__(self):
        self.fh = open(self.sf, "a")
        fcntl.flock(self.fh.fileno(), fcntl.LOCK_EX)
        return self

    def __exit__(self, *a):
        fcntl.flock(self.fh.fileno(), fcntl.LOCK_UN)
        self.fh.close()


def _write_json(sf, obj):
    tmp = sf + ".tmp"
    with open(tmp, "w") as fout:
        json.dump(obj, fout)
    os.rename(tmp, sf)


def _names(d, prefix):
    return sorted(f[len(prefix):] for f in os.listdir(d)
                  if f.startswith(prefix) and not f.endswith(".tmp"))


def _pid_alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def _claim_if_complete(d, n, tag):
    """Under the lock: 'lead' (with the claimed entries) when every expected step has
    arrived and at least two want reads, 'solo' when this step is the only one left
    wanting reads, else None (keep waiting)."""
    pending = _names(d, "req.")
    absent = _names(d, "absent.")
    claimed = _names(d, "run.")
    if tag not in pending:
        return None
    if len(pending) + len(absent) + len(claimed) < n:
        return None
    if len(pending) == 1:
        os.rename(os.path.join(d, "req." + tag), os.path.join(d, "absent." + tag))
        return ("solo", None)
    entries = []
    for t in pending:
        with open(os.path.join(d, "req." + t)) as fin:
            entries.append(json.load(fin))
        _write_json(os.path.join(d, "run." + t), {"leader": os.getpid()})
        os.remove(os.path.join(d, "req." + t))
    return ("lead", entries)


def _run_shared(d, entries):
    """Run one manifest gather for entries; write done./fail. markers for each."""
    from downstream_unified import write_td_manifest
    e0 = entries[0]
    sf_manifest = os.path.join(d, "td_manifest.txt")
    write_td_manifest([(e["tag"], e["sites"], e["extnd"], e["clip_fq"], e["disc_fa"])
                       for e in entries], sf_manifest)
    cmd = [e0["scan_bin"], "--bam", e0["bams"], "--reference", e0["reference"],
           "--td-manifest", sf_manifest,
           "--threads", str(sum(int(e["n_jobs"]) for e in entries)),
           "--td-near-clip", str(int(e0["near_clip"]))]
    print("[td-gather] shared: " + " ".join(cmd), flush=True)
    ok = False
    try:
        ok = subprocess.run(cmd).returncode == 0
    finally:
        for e in entries:
            open(os.path.join(d, ("done." if ok else "fail.") + e["tag"]), "w").close()
    return ok


def gather(spec, x_filter, sf_sites, extnd, sf_clip_fq, sf_disc_fa, s_scan_bin, tag,
           near_clip):
    """Gather this step's transduction reads, shared with the other flanked steps when
    they arrive in time, else alone with x_filter.native_td_gather. Same outputs either
    way."""
    d, n = spec
    tag = str(tag)

    def alone(why):
        sys.stderr.write("[td-gather] {0}: own gather ({1})\n".format(tag, why))
        sys.stderr.flush()
        x_filter.native_td_gather(sf_sites, extnd, sf_clip_fq, sf_disc_fa, s_scan_bin)

    sf_lock = os.path.join(d, "lock")
    b_empty = os.path.getsize(sf_sites) == 0 if os.path.isfile(sf_sites) else True
    if b_empty:
        with _Lock(sf_lock):
            open(os.path.join(d, "absent." + tag), "w").close()
        return alone("no sites")
    l_bams = []
    with open(x_filter.sf_bam_list) as fin:
        for line in fin:
            if line.strip():
                l_bams.append(line.split()[0])
    entry = {"tag": tag, "sites": os.path.abspath(sf_sites), "extnd": int(extnd),
             "clip_fq": os.path.abspath(sf_clip_fq), "disc_fa": os.path.abspath(sf_disc_fa),
             "n_jobs": int(x_filter.n_jobs), "bams": " ".join(l_bams),
             "reference": x_filter.sf_reference, "scan_bin": s_scan_bin,
             "near_clip": int(near_clip)}
    with _Lock(sf_lock):
        _write_json(os.path.join(d, "req." + tag), entry)
        got = _claim_if_complete(d, n, tag)
    wait_s = float(os.environ.get(WAIT_ENV, "30"))
    t0 = time.monotonic()
    while got is None:
        sf_run = os.path.join(d, "run." + tag)
        if os.path.exists(sf_run):
            # Claimed: wait for the leader's marker.
            with open(sf_run) as fin:
                leader = int(json.load(fin)["leader"])
            while True:
                if os.path.exists(os.path.join(d, "done." + tag)):
                    sys.stderr.write("[td-gather] {0}: shared gather by pid {1}, waited "
                                     "{2:.2f} s\n".format(tag, leader, time.monotonic() - t0))
                    sys.stderr.flush()
                    return "shared"
                if os.path.exists(os.path.join(d, "fail." + tag)):
                    return alone("shared gather failed")
                if not _pid_alive(leader):
                    if os.path.exists(os.path.join(d, "done." + tag)):
                        continue
                    return alone("shared gather process ended")
                time.sleep(POLL_S)
        time.sleep(POLL_S)
        with _Lock(sf_lock):
            if os.path.exists(sf_run):
                continue
            got = _claim_if_complete(d, n, tag)
            if got is None and time.monotonic() - t0 > wait_s:
                os.rename(os.path.join(d, "req." + tag), os.path.join(d, "absent." + tag))
                got = ("solo", None)
    kind, entries = got
    if kind == "solo":
        return alone("no partner") or "alone"
    if not _run_shared(d, entries):
        return alone("shared gather failed")
    return "shared-lead"
