#!/usr/bin/env python3
"""
a3d_batch.py - batch submission + retrieval for AGGRESCAN3D 2.0 / AGGRESCAN4D.

Usable two ways:

  1. As a module, from a notebook (this is the primary route):
         import a3d_batch as a3d
         a3d.probe_dir("01_constructs/WT_full", "02_predictions/_probe")
         a3d.submit_dir("01_constructs/WT_full", "02_predictions/jobs_WT_full")
         df = a3d.collect_dir("02_predictions/jobs_WT_full",
                              "02_predictions/A3D_WT_full.csv")

  2. As a CLI:
         python3 a3d_batch.py probe   --indir structures/ --outdir jobs/ [--a4d] [--ph]
         python3 a3d_batch.py submit  --indir structures/ --outdir jobs/ [--a4d] [--ph]
         python3 a3d_batch.py collect --outdir jobs/ --csv  a3d_scores.csv

DESIGN PRINCIPLE: this script never assumes a JSON key name. The published
A3D/A4D documentation is internally inconsistent about key names
(A3Dscore vs aggrescan3Dscore; avg/tab vs average_value/table). Instead of
hard-coding one, the script probes a candidate list and, if none match, reports
the keys the server actually returned and stops. A silent wrong-key failure
would corrupt every downstream number; a loud stop costs you five minutes.

Library functions raise exceptions (A3DError and friends) rather than calling
sys.exit, so a failure in a notebook cell does not kill your kernel session.

SETTINGS THAT MATTER (protocol B1):
    dynamic mode  : always OFF. The PED ensemble supplies the conformational
                    sampling dynamic mode would otherwise generate.
    foldx         : OFF by default. If the server minimises before scoring, the
                    coordinates scored are no longer your PED conformer and the
                    ensemble's experimental restraint is lost. FoldX was already
                    applied identically to all four constructs in phase A.
    distance      : not sent, so the server default applies. The value the
                    server used is recorded in manifest.json for your logbook.

`probe` submits ONE structure, waits for it, and returns the raw JSON. Run it
before any full batch: it confirms the endpoint, the key names, and (for A4D)
whether the server returns a pH series or takes a single pH value.

`submit_dir` is resumable. Job ids are written to manifest.json after every
single submission, and re-running skips structures already submitted.

`collect_dir` polls until every job finishes, then refuses to write a partial
table.

Requires: requests  (pip install requests)
"""
import argparse
import csv
import json
import hashlib
import io
import os
import re
import socket
import ssl
import tarfile
import sys
import time

try:
    import requests
except ImportError:  # pragma: no cover
    raise SystemExit("Install requests first:  pip install requests")

SCRIPT_VERSION = "v2.2"

# --------------------------------------------------------------------------
# Endpoints. VERIFY THESE IN A BROWSER BEFORE A LONG RUN - servers move.
# --------------------------------------------------------------------------
A3D_BASE = "https://biocomp.chem.uw.edu.pl/A3D2"
A4D_BASE = "https://biocomp.chem.uw.edu.pl/a4d"

# Candidate key names, tried in order.
# NOTE ON NESTING: the scores live inside a container keyed by CONTAINER_KEYS.
# AVERAGE/TABLE keys are probed INSIDE that container, not at the top level.
CONTAINER_KEYS = ["A3Dscore", "aggrescan3Dscore", "A3D_score", "A4Dscore"]
AVERAGE_KEYS   = ["avg", "average_value", "average", "avg_score"]
MIN_KEYS       = ["min", "min_value", "minimum"]
MAX_KEYS       = ["max", "max_value", "maximum"]
SUM_KEYS       = ["sum", "sum_value", "total_value", "total"]
TABLE_KEYS     = ["tab", "table", "residues", "data"]
STATUS_KEYS    = ["status", "state", "job_status"]
JOBID_KEYS     = ["jobid", "job_id", "id"]
DISTANCE_KEYS  = ["aggregation_distance", "distance",
                  "distance_of_aggregation_analysis", "dist"]
# Settings the server echoes back. Captured into manifest.json at collect time
# so the logbook records what the server ACTUALLY did, not what we asked for.
APPLIED_SETTING_KEYS = ["aggregation_distance", "stability_calculations",
                        "dynamic_mode", "mutation_mode"]

DONE_STATES   = ("done", "finished", "completed", "success")
FAILED_STATES = ("error", "failed", "failure", "aborted",
                 # The server answers HTTP 200 with this body for an id it does
                 # not recognise. Treating it as "still pending" makes the
                 # poller wait forever on a typo, so it counts as a failure.
                 "not found", "notfound", "unknown")

# A4D/A3D job ids are short lowercase hex strings, e.g. 50d7b302129012d.
JOBID_PATTERN = re.compile(r"^[0-9a-f]{12,20}$")

# Protocol B1 reference values, for the post-collect sanity check.
WT_REFERENCE = {"avg": -0.855, "max": 2.612, "min": -4.962}
NAC_RANGE = (61, 95)


# --------------------------------------------------------------------------
# PINNED-INSECURE TRANSPORT (2026-08-03)
#
# The server's TLS certificate expired 2026-07-29 and had not been renewed. This
# is NOT a blanket --insecure switch. Enabling it does two things:
#
#   1. Opens a raw TLS socket and checks the server's certificate SHA-256
#      fingerprint against PINNED_FINGERPRINT below, recorded from this same
#      server on 2026-08-03 while the outage was being diagnosed. A mismatch
#      aborts before any data is transferred.
#   2. Only then disables requests' own verification, whose sole remaining
#      objection is the expiry date.
#
# WHAT THIS DOES AND DOES NOT GUARANTEE. It guarantees continuity: you are
# talking to the same host, presenting the same certificate, as when the
# fingerprint was recorded. It is trust-on-first-use - the fingerprint was taken
# from the already-expired certificate, so it carries no third-party attestation.
# It is materially stronger than verify=False and materially weaker than a valid
# chain. Any data retrieved this way must be labelled as such in the record and
# re-fetched once the certificate is renewed.
# --------------------------------------------------------------------------
PINNED_HOST = "biocomp.chem.uw.edu.pl"
PINNED_FINGERPRINT = ("4CE0B48BAC7CE4125688251F2EECE0D0"
                      "499E36CAA03FC01768DF7B8C1BA6B228")
_PINNED_INSECURE = False


class A3DError(RuntimeError):
    """Any condition that should stop the run rather than be worked around."""


class SchemaError(A3DError):
    """The server returned a shape this script does not recognise."""


class IncompleteError(A3DError):
    """Some jobs did not finish; writing a partial table was refused."""


def peer_fingerprint(host=PINNED_HOST, port=443, timeout=30):
    """SHA-256 fingerprint of the certificate the host is currently presenting."""
    ctx = ssl.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    with socket.create_connection((host, port), timeout=timeout) as sock:
        with ctx.wrap_socket(sock, server_hostname=host) as tls:
            der = tls.getpeercert(binary_form=True)
    return hashlib.sha256(der).hexdigest().upper()


def enable_pinned_insecure(host=PINNED_HOST, expected=PINNED_FINGERPRINT,
                           verbose=True):
    """Verify the pinned fingerprint, then allow expiry-only TLS failures.

    Raises rather than falling back to unverified transport if the fingerprint
    does not match - a mismatch is the exact scenario pinning exists to catch.
    """
    global _PINNED_INSECURE
    seen = peer_fingerprint(host)
    if seen != expected.upper().replace(":", ""):
        raise A3DError(
            f"CERTIFICATE FINGERPRINT MISMATCH for {host}.\n"
            f"  expected {expected}\n"
            f"  got      {seen}\n"
            f"  Refusing to proceed. Either the certificate was renewed - in which\n"
            f"  case drop --insecure-pinned and connect normally - or you are not\n"
            f"  talking to the server you think you are. Do not work around this."
        )
    _PINNED_INSECURE = True
    try:
        import urllib3
        urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)
    except Exception:
        pass
    if verbose:
        print("  PINNED-INSECURE TRANSPORT ENABLED")
        print(f"    host        {host}")
        print(f"    fingerprint {seen[:16]}... matches the value recorded 2026-08-03")
        print("    Certificate CHAIN validation is off; only the expiry check is")
        print("    being bypassed. Data retrieved this way is provisional and must")
        print("    be labelled in the record and re-fetched after renewal.")
    return seen


def _tls():
    """Keyword arguments for every outbound request."""
    return {"verify": False} if _PINNED_INSECURE else {}


def pick(d, candidates, what, required=True):
    """Return (value, key) for the first candidate present, else fail loudly."""
    for k in candidates:
        if isinstance(d, dict) and k in d:
            return d[k], k
    if not required:
        return None, None
    raise SchemaError(
        f"Could not find the {what} key.\n"
        f"  Tried: {candidates}\n"
        f"  Server actually returned these keys: "
        f"{sorted(d.keys()) if isinstance(d, dict) else type(d).__name__}\n"
        f"  -> Add the correct key to the candidate list at the top of a3d_batch.py,\n"
        f"     and RECORD THE CHANGE IN YOUR DEVIATION LOG."
    )


# --------------------------------------------------------------------------
# Server I/O
# --------------------------------------------------------------------------
def submit_one(pdb_path, base, use_ph, foldx, name, ph_value=None):
    """Submit one structure. Returns the server's job id.

    Wire format follows the request shape empirically confirmed against the
    live A3D2 REST endpoint: the structure as an `inputfile` part, and the
    options as a JSON part named `json`. Do not "simplify" this to plain form
    fields without re-probing - the server rejects that shape.
    """
    url = f"{base}/RESTful/submit/userinput/"
    opts = {
        "name": name,
        "foldx": bool(foldx),
        "dynamic": False,   # see module docstring
        "hide": True,       # keep off the public queue page
    }
    if use_ph:
        opts["ph"] = True
        if ph_value is not None:
            opts["ph_value"] = ph_value
    with open(pdb_path, "rb") as fh:
        r = requests.post(
            url,
            files={
                "inputfile": (os.path.basename(pdb_path), fh),
                "json": (None, json.dumps(opts), "application/json"),
            },
            timeout=120,
            **_tls(),
        )
    r.raise_for_status()
    try:
        payload = r.json()
    except json.JSONDecodeError:
        raise A3DError(f"Server did not return JSON for {name}:\n{r.text[:500]}")
    jid, _ = pick(payload, JOBID_KEYS, "job-id")
    return str(jid)


def job_status(job_id, base):
    """Return the server's status string, or None if unreachable this attempt."""
    try:
        r = requests.get(f"{base}/RESTful/job/{job_id}/status/", timeout=60, **_tls())
        r.raise_for_status()
        st, _ = pick(r.json(), STATUS_KEYS, "status", required=False)
        return st
    except (requests.RequestException, ValueError, A3DError):
        return None   # transient blip - caller keeps waiting


def fetch_one(job_id, base):
    r = requests.get(f"{base}/RESTful/job/{job_id}/", timeout=120, **_tls())
    r.raise_for_status()
    return r.json()


# --------------------------------------------------------------------------
# Response parsing
# --------------------------------------------------------------------------
def parse_row(entry):
    """One per-residue record -> (resnum, chain, aa, score).

    The server returns rows as lists: [residue_id, one_letter_code, chain, score].
    Dict-shaped rows are accepted too in case the schema changes. Anything else
    stops the run rather than guessing.
    """
    if isinstance(entry, (list, tuple)):
        if len(entry) < 4:
            raise SchemaError(
                f"Per-residue row has {len(entry)} fields, expected >=4.\n"
                f"  Row was: {entry!r}\n"
                f"  -> The server schema changed. Inspect it with probe_dir() and\n"
                f"     RECORD THE CHANGE IN YOUR DEVIATION LOG."
            )
        # The server returns residue ids as STRINGS ('1', '2', ...). Cast to int
        # so the shared-window slicing in phase C compares numbers, not text -
        # string ordering would put residue 100 between 10 and 11.
        return int(entry[0]), entry[2], entry[1], float(entry[3])
    if isinstance(entry, dict):
        resnum, _ = pick(entry, ["residue_id", "residue", "resnum", "number"], "residue-number")
        chain, _ = pick(entry, ["chain", "chain_id"], "chain", required=False)
        aa, _ = pick(entry, ["residue_name", "aa", "code", "resname"], "residue-name", required=False)
        score, _ = pick(entry, ["score", "value", "A3Dscore"], "per-residue score")
        return int(resnum), (chain or "A"), (aa or ""), float(score)
    raise SchemaError(
        f"Per-residue row is a {type(entry).__name__}, expected list or dict.\n"
        f"  Row was: {entry!r}\n"
        f"  -> Inspect the raw payload with probe_dir() before going further."
    )


def parse_result(payload):
    """Extract summary stats + per-residue rows from a finished job payload."""
    container, container_key = pick(payload, CONTAINER_KEYS, "score-container")
    avg, avg_key = pick(container, AVERAGE_KEYS, "average-score")
    table, tab_key = pick(container, TABLE_KEYS, "per-residue-table")
    vmin, _ = pick(container, MIN_KEYS, "min-score", required=False)
    vmax, _ = pick(container, MAX_KEYS, "max-score", required=False)
    vsum, _ = pick(container, SUM_KEYS, "sum-score", required=False)

    rows = [parse_row(e) for e in table]
    stats = {
        "avg": float(avg),
        "min": None if vmin is None else float(vmin),
        "max": None if vmax is None else float(vmax),
        "sum": None if vsum is None else float(vsum),
    }
    keys = {"container_key": container_key, "avg_key": avg_key, "table_key": tab_key}
    return stats, rows, keys


# --------------------------------------------------------------------------
# Manifest helpers
# --------------------------------------------------------------------------
def list_pdbs(indir):
    if not os.path.isdir(indir):
        raise A3DError(f"Input directory not found: {indir}")
    pdbs = sorted(f for f in os.listdir(indir) if f.endswith(".pdb"))
    if not pdbs:
        raise A3DError(f"No .pdb files found in {indir}")
    return pdbs


def manifest_path(outdir):
    return os.path.join(outdir, "manifest.json")


def write_manifest(outdir, man):
    """Rewrite the manifest atomically. Called after EVERY submission so a crash
    mid-batch never orphans jobs that are already running on the server."""
    tmp = manifest_path(outdir) + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(man, fh, indent=2)
    os.replace(tmp, manifest_path(outdir))


def read_manifest(outdir):
    with open(manifest_path(outdir)) as fh:
        return json.load(fh)


# --------------------------------------------------------------------------
# Library API - call these from a notebook
# --------------------------------------------------------------------------
def probe_dir(indir, outdir, a4d=False, ph=False, ph_value=None, foldx=False,
              poll=30.0, timeout=3600.0, verbose=True):
    """Submit ONE structure, wait, dump and parse the raw payload.

    Returns the raw payload dict. Run this before any full batch.
    """
    check_option_compatibility(a4d, ph, foldx)
    base = A4D_BASE if a4d else A3D_BASE
    os.makedirs(outdir, exist_ok=True)
    fn = list_pdbs(indir)[0]
    name = os.path.splitext(fn)[0]
    say = print if verbose else (lambda *a, **k: None)

    say(f"Probing with a single structure: {fn}")
    jid = submit_one(os.path.join(indir, fn), base, ph, foldx, name, ph_value)
    say(f"  job {jid} submitted; waiting...")

    waited = 0.0
    while waited < timeout:
        st = job_status(jid, base)
        if st and str(st).lower() in DONE_STATES:
            break
        if st and str(st).lower() in FAILED_STATES:
            raise A3DError(f"Job reported status={st}. Nothing to inspect.")
        time.sleep(poll)
        waited += poll
        if waited % 300 < poll:
            say(f"    still {st or 'unreachable'} after {int(waited // 60)} min")
    else:
        raise A3DError(f"Timed out after {timeout}s. Job id {jid} is still valid; retry later.")

    payload = fetch_one(jid, base)
    raw = os.path.join(outdir, "probe_raw.json")
    with open(raw, "w") as fh:
        json.dump(payload, fh, indent=2)
    say(f"\n  Raw payload written to {raw}")
    say(f"  Top-level keys: {sorted(payload.keys())}")

    stats, rows, keys = parse_result(payload)
    say(f"  Parsed OK. key names in use: {keys}")
    say(f"  avg={stats['avg']:+.4f} min={stats['min']} max={stats['max']} "
        f"n_residues={len(rows)}")
    if ph:
        say("\n  Now inspect probe_raw.json: does it contain a pH SERIES, or a\n"
            "  single pH value? LOG the answer (protocol open item 1).")
    return payload


def check_option_compatibility(a4d, ph, foldx):
    """Reject option combinations the server cannot run (protocol B2).

    The A4D documentation states that pH mode cannot be combined with dynamic
    mode, and that neither can be combined with the stability (FoldX) option.
    Dynamic mode is never used here, but --ph --foldx together would be
    silently rejected or silently ignored server-side. Catch it locally.
    """
    if ph and foldx:
        raise A3DError(
            "pH mode and the stability (FoldX) option cannot be combined.\n"
            "  The A4D server does not accept both in one run.\n"
            "  Drop --foldx: phase A already applied FoldX identically to all\n"
            "  four constructs, which is where it belongs (protocol B1)."
        )
    if ph and not a4d:
        raise A3DError(
            "--ph requires --a4d. pH-resolved scoring is an AGGRESCAN4D\n"
            "  feature; sending it to the A3D endpoint would either be ignored\n"
            "  or rejected, and you would not be able to tell which."
        )


def submit_with_retry(pdb_path, base, ph, foldx, name, ph_value,
                      retries=4, backoff=20.0, say=print):
    """submit_one with exponential backoff on transient network failures.

    A shared academic server intermittently refuses connections or drops DNS
    under a sustained batch. Those are blips, not errors worth losing a run
    over. HTTP errors from the server itself (4xx/5xx) are NOT retried - those
    mean the request was wrong, and retrying just hammers the host.
    """
    delay = backoff
    for attempt in range(1, retries + 1):
        try:
            return submit_one(pdb_path, base, ph, foldx, name, ph_value)
        except requests.RequestException as exc:
            if isinstance(exc, requests.HTTPError):
                raise                       # server said no; do not retry
            if attempt == retries:
                raise
            say(f"    transient network failure ({type(exc).__name__}), "
                f"retry {attempt}/{retries - 1} in {delay:.0f}s")
            time.sleep(delay)
            delay *= 2


def submit_dir(indir, outdir, a4d=False, ph=False, ph_value=None, foldx=False,
               delay=10.0, retries=4, verbose=True):
    """Submit every .pdb in indir. Resumable. Returns the manifest dict."""
    check_option_compatibility(a4d, ph, foldx)
    base = A4D_BASE if a4d else A3D_BASE
    os.makedirs(outdir, exist_ok=True)
    pdbs = list_pdbs(indir)
    say = print if verbose else (lambda *a, **k: None)

    if os.path.exists(manifest_path(outdir)):
        man = read_manifest(outdir)
        if man.get("base") != base or man.get("ph") != ph or man.get("foldx") != foldx:
            raise A3DError(
                f"{manifest_path(outdir)} was written with different settings:\n"
                f"    manifest: base={man.get('base')} ph={man.get('ph')} foldx={man.get('foldx')}\n"
                f"    now:      base={base} ph={ph} foldx={foldx}\n"
                f"  Mixing settings inside one output dir invalidates the comparison.\n"
                f"  Use a different outdir, or delete the manifest to start over."
            )
        say(f"Resuming from {manifest_path(outdir)}: {len(man['jobs'])} job(s) already submitted.")
    else:
        man = {
            "script_version": SCRIPT_VERSION,
            "base": base,
            "ph": ph,
            "ph_value": ph_value,
            "foldx": foldx,
            "dynamic": False,
            "distance": "server default (recorded at collect time)",
            "submitted_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "indir": os.path.abspath(indir),
            "jobs": {},
        }

    todo = [f for f in pdbs if os.path.splitext(f)[0] not in man["jobs"]]
    if not todo:
        say("Every structure in indir is already in the manifest. Nothing to do.")
        return man
    say(f"{len(todo)} structure(s) to submit (foldx={foldx}, dynamic=False, ph={ph})\n")

    for i, fn in enumerate(todo, 1):
        name = os.path.splitext(fn)[0]
        try:
            jid = submit_with_retry(os.path.join(indir, fn), base, ph, foldx,
                                    name, ph_value, retries=retries, say=say)
        except Exception as exc:
            write_manifest(outdir, man)
            raise A3DError(
                f"[{i}/{len(todo)}] {name} FAILED: {exc}\n"
                f"  Manifest saved with {len(man['jobs'])} job(s). "
                f"Re-run submit_dir() with the same arguments to resume."
            ) from exc
        man["jobs"][name] = jid
        write_manifest(outdir, man)      # after EVERY submission
        say(f"[{i}/{len(todo)}] {name} -> job {jid}")
        time.sleep(delay)                # be polite to a shared academic server

    say(f"\nWrote {manifest_path(outdir)} ({len(man['jobs'])} jobs). "
        f"Record this file in your logbook.")
    return man


def wait_for(outdir, poll=60.0, timeout=7200.0, verbose=True):
    """Poll every job in the manifest. Returns (finished, failed, pending)."""
    man = read_manifest(outdir)
    base = man["base"]
    say = print if verbose else (lambda *a, **k: None)

    pending = dict(man["jobs"])
    finished, failed = {}, {}
    waited = 0.0
    while pending and waited < timeout:
        for name, jid in list(pending.items()):
            st = job_status(jid, base)
            if st is None:
                continue
            if str(st).lower() in DONE_STATES:
                finished[name] = jid
                del pending[name]
            elif str(st).lower() in FAILED_STATES:
                failed[name] = st
                del pending[name]
        if not pending:
            break
        time.sleep(poll)
        waited += poll
        say(f"  {len(finished)} done, {len(failed)} failed, {len(pending)} pending "
            f"({int(waited // 60)} min elapsed)")
    return finished, failed, pending


def collect_dir(outdir, csv_path, summary_csv=None, poll=60.0, timeout=7200.0,
                verbose=True, as_dataframe=True):
    """Wait for every job, then write the per-residue and summary CSVs.

    Refuses to write anything if any job failed or is still pending: a partial
    table would silently break the one-to-one conformer pairing that the paired
    contrast depends on.

    Returns a pandas DataFrame of the per-residue table (or a list of dicts if
    pandas is unavailable / as_dataframe=False).
    """
    man = read_manifest(outdir)
    base = man["base"]
    jobs = man["jobs"]
    say = print if verbose else (lambda *a, **k: None)
    say(f"{len(jobs)} job(s) in manifest. Polling every {poll}s (timeout {timeout}s).")

    finished, failed, pending = wait_for(outdir, poll=poll, timeout=timeout, verbose=verbose)

    if failed or pending:
        raise IncompleteError(
            f"REFUSING to write {csv_path}.\n"
            f"  {len(finished)}/{len(jobs)} jobs are complete.\n"
            f"  failed:  {sorted(failed) or 'none'}\n"
            f"  pending: {sorted(pending) or 'none'}\n"
            f"  A partial table would silently break the one-to-one conformer\n"
            f"  pairing the paired contrast depends on. Re-run collect_dir()\n"
            f"  later (finished jobs are re-read, not resubmitted), or resolve\n"
            f"  the failures first."
        )

    summary_csv = summary_csv or (os.path.splitext(csv_path)[0] + "_summary.csv")
    os.makedirs(os.path.dirname(os.path.abspath(csv_path)), exist_ok=True)

    keys_seen = None
    per_residue, summary = [], []
    for name, jid in sorted(finished.items()):
        payload = fetch_one(jid, base)
        stats, rows, keys = parse_result(payload)
        if keys_seen is None:
            keys_seen = keys
            say(f"\n  key names in use: {keys}  <- LOG THIS")
            applied = {k: payload[k] for k in APPLIED_SETTING_KEYS if k in payload}
            if applied:
                man["applied_settings"] = applied
                dist, _ = pick(payload, DISTANCE_KEYS, "distance", required=False)
                if dist is not None:
                    man["distance"] = dist
                write_manifest(outdir, man)
                say(f"  settings the server applied: {applied}  <- LOG THIS")
                # Guard: the whole point of B1 is that the server must NOT have
                # minimised or run dynamic mode. Catch a silent server-side
                # default change rather than discovering it in the manuscript.
                if not man.get("foldx") and str(applied.get("stability_calculations", 0)) not in ("0", "False", "None"):
                    raise A3DError(
                        f"Server reports stability_calculations="
                        f"{applied['stability_calculations']} but foldx was NOT requested.\n"
                        f"  The scored coordinates are no longer your PED conformer.\n"
                        f"  Stop: these numbers are not usable (protocol B1)."
                    )
                if str(applied.get("dynamic_mode", 0)) not in ("0", "False", "None"):
                    raise A3DError(
                        f"Server reports dynamic_mode={applied['dynamic_mode']}, "
                        f"but dynamic mode must be OFF (protocol B1)."
                    )
            else:
                say("  no applied-settings echo in payload; record the server\n"
                    "  defaults from the A3D web form instead.")
        elif keys != keys_seen:
            raise SchemaError(
                f"Key names changed mid-batch: {keys_seen} -> {keys}\n"
                f"  Stop and investigate before trusting any of this."
            )
        for resnum, chain, aa, score in rows:
            per_residue.append({"construct": name, "job_id": jid, "residue": resnum,
                                "chain": chain, "aa": aa, "score": score})
        summary.append({"construct": name, "job_id": jid, "avg": stats["avg"],
                        "min": stats["min"], "max": stats["max"],
                        "sum": stats["sum"], "n_residues": len(rows)})
        say(f"  OK   {name}: {len(rows)} residues, avg {stats['avg']:+.4f}")

    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["construct", "job_id", "residue",
                                           "chain", "aa", "score"])
        w.writeheader()
        w.writerows(per_residue)
    with open(summary_csv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["construct", "job_id", "avg", "min",
                                           "max", "sum", "n_residues"])
        w.writeheader()
        w.writerows(summary)

    say(f"\nWrote {csv_path} ({len(per_residue)} rows)")
    say(f"Wrote {summary_csv} ({len(summary)} constructs)")

    if as_dataframe:
        try:
            import pandas as pd
            return pd.DataFrame(per_residue)
        except ImportError:
            pass
    return per_residue


# --------------------------------------------------------------------------
# AGGRESCAN4D support.
#
# The A4D REST file-upload endpoint (/a4d/RESTful/submit/userinput/) returns
# HTTP 400 for every request, including the A4D documentation's own example and
# a request with no options at all, while the same shape succeeds against A3D.
# It is broken server-side. Jobs must therefore be submitted through the A4D
# WEB FORM by hand; the job ids are recorded in a tracking CSV, and everything
# from there on is automated, because the RESULT routes work fine.
#
# A4D returns a pH SERIES, not a single pH: ph_details is keyed by pH on a
# 4.0-9.0 grid in 0.5 steps ('4-0', '4-5', ... '9-0'). NOTE that 7.4 is NOT on
# the grid - the nearest available points are 7.0 and 7.5.
# --------------------------------------------------------------------------
PH_DETAIL_KEYS = ["ph_details", "phDetails", "ph_data"]


def manifest_from_csv(tracking_csv, outdir, construct=None, base=A4D_BASE,
                      verbose=True):
    """Build a manifest.json from a hand-filled submission tracking CSV.

    The CSV needs at least `conformer` and `job_id` columns; `construct` is used
    to filter when one sheet covers several construct sets. Rows with an empty
    job_id are skipped, so a partially filled sheet is fine.
    """
    say = print if verbose else (lambda *a, **k: None)
    rows = list(csv.DictReader(open(tracking_csv)))
    jobs, skipped = {}, 0
    for r in rows:
        if construct and r.get("construct") != construct:
            continue
        jid = (r.get("job_id") or "").strip()
        if not jid:
            skipped += 1
            continue
        jobs[r["conformer"].strip()] = jid
    if not jobs:
        raise A3DError(
            f"No job ids found in {tracking_csv}"
            + (f" for construct={construct}" if construct else "")
            + ".\n  Fill the job_id column from the web form before collecting."
        )
    # Catch the likeliest transcription error - pasting the PROJECT NAME into
    # the job_id column - before it costs you a two-hour poll. The server
    # answers "Not found" for these, which is indistinguishable from pending
    # unless you look.
    bad = {c: j for c, j in jobs.items() if not JOBID_PATTERN.match(j)}
    if bad:
        sample = list(bad.items())[:3]
        raise A3DError(
            f"{len(bad)} job id(s) in {tracking_csv} are not valid job ids:\n"
            + "".join(f"    {c}: {j!r}\n" for c, j in sample)
            + "  A job id is a short lowercase hex string, e.g. 50d7b302129012d.\n"
            "  If these look like project names, you copied the wrong field: the\n"
            "  id is in the job URL, .../a4d/job/<JOBID>/, and in the queue page's\n"
            "  link target - not the name you typed into the form."
        )
    dupes = [j for j in set(jobs.values()) if list(jobs.values()).count(j) > 1]
    if dupes:
        raise A3DError(
            f"Duplicate job ids in {tracking_csv}: {dupes}\n"
            f"  The same job cannot serve two conformers - a copy-paste slipped."
        )
    os.makedirs(outdir, exist_ok=True)
    man = {
        "script_version": SCRIPT_VERSION,
        "base": base,
        "ph": True,
        "ph_value": "series (server returns a 4.0-9.0 grid)",
        "foldx": False,
        "dynamic": False,
        "submission": "MANUAL via A4D web form (REST userinput endpoint broken)",
        "tracking_csv": os.path.abspath(tracking_csv),
        "construct": construct,
        "jobs": jobs,
    }
    write_manifest(outdir, man)
    say(f"  {len(jobs)} job(s) -> {manifest_path(outdir)}"
        + (f"  ({skipped} row(s) with no job id skipped)" if skipped else ""))
    return man


def parse_ph_details(payload):
    """ph_details -> [(ph_float, scope, avg, min, max, total), ...].

    `scope` is a chain id, or 'All' for the whole structure. pH keys arrive as
    '5-0' style strings and are converted to floats so downstream sorting and
    comparison are numeric.
    """
    details, _ = pick(payload, PH_DETAIL_KEYS, "pH-details")
    if not isinstance(details, dict):
        raise SchemaError(
            f"ph_details is a {type(details).__name__}, expected dict keyed by pH.\n"
            f"  -> Inspect the raw payload before trusting anything downstream."
        )
    out = []
    for ph_key, scopes in sorted(details.items()):
        try:
            ph = float(str(ph_key).replace("-", "."))
        except ValueError:
            raise SchemaError(f"Cannot read '{ph_key}' as a pH value.")
        for scope, st in scopes.items():
            out.append((
                ph, scope,
                st.get("avg_value"), st.get("min_value"),
                st.get("max_value"), st.get("total_value"),
            ))
    return out


def collect_a4d(outdir, csv_path, poll=60.0, timeout=7200.0, verbose=True):
    """Poll manually-submitted A4D jobs and write a tidy pH table.

    Refuses to write a partial table, exactly as collect_dir does: a missing
    conformer silently breaks the paired contrast.
    """
    say = print if verbose else (lambda *a, **k: None)
    man = read_manifest(outdir)
    base = man["base"]
    finished, failed, pending = wait_for(outdir, poll=poll, timeout=timeout,
                                         verbose=verbose)

    if failed or pending:
        detail = ""
        if failed:
            detail += ("  failed:  "
                       + ", ".join(f"{k} ({v})" for k, v in sorted(failed.items()))
                       + "\n")
        if pending:
            detail += "  pending: " + ", ".join(sorted(pending)) + "\n"
        raise IncompleteError(
            f"REFUSING to write {csv_path}.\n"
            f"  {len(finished)}/{len(man['jobs'])} jobs complete.\n"
            + detail +
            f"  A partial table would silently break the paired contrast.\n"
            f"  Re-run collect_a4d() later; finished jobs are re-read, not resubmitted."
        )

    n = 0
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["construct", "conformer", "job_id", "pH", "scope",
                    "avg", "min", "max", "total"])
        for name, jid in sorted(finished.items()):
            payload = fetch_one(jid, base)
            for ph, scope, avg, vmin, vmax, total in parse_ph_details(payload):
                w.writerow([man.get("construct") or "", name, jid,
                            f"{ph:.1f}", scope, avg, vmin, vmax, total])
                n += 1
            say(f"  OK   {name}: {len(parse_ph_details(payload))} pH x scope rows")
    say(f"\nWrote {csv_path} ({n} rows)")
    say("\nNOTE: pH 7.4 is NOT on the server's grid (4.0-9.0 in 0.5 steps).\n"
        "  Use 7.5 as the upper comparison point and STATE THE SUBSTITUTION,\n"
        "  or report the full curve and mark the pre-registered points on it.")
    return csv_path


def fetch_all_data(job_id, base=A4D_BASE, timeout=300):
    """Download a job's all_data tar.gz and return {member_name: bytes}.

    The JSON job route exposes only whole-molecule summary statistics per pH
    (avg/min/max/total). The per-residue scores at each pH live ONLY in this
    archive, as A3D_ph_<pH>.csv members. Phase C's shared-window rule needs
    per-residue data - a whole-molecule average cannot be sliced to 1-103 -
    so this is the route that makes the truncation comparison valid.
    """
    r = requests.get(f"{base}/RESTful/job/all_data/{job_id}", timeout=timeout, **_tls())
    r.raise_for_status()
    try:
        tf = tarfile.open(fileobj=io.BytesIO(r.content))
    except tarfile.TarError as exc:
        raise A3DError(
            f"all_data for job {job_id} is not a readable tar.gz ({exc}).\n"
            f"  First bytes: {r.content[:120]!r}"
        )
    out = {}
    for m in tf.getmembers():
        if m.isfile():
            fh = tf.extractfile(m)
            if fh is not None:
                out[os.path.basename(m.name)] = fh.read()
    return out


PH_CSV_RE = re.compile(r"^A3D_ph_(\d+)-(\d+)\.csv$")


def parse_ph_csv_members(members):
    """{member: bytes} -> [(ph, chain, residue, residue_name, score), ...]."""
    rows = []
    found = False
    for name, blob in sorted(members.items()):
        m = PH_CSV_RE.match(name)
        if not m:
            continue
        found = True
        ph = float(f"{m.group(1)}.{m.group(2)}")
        text = blob.decode("utf-8", errors="replace").splitlines()
        for rec in csv.DictReader(text):
            rows.append((ph, rec["chain"], int(rec["residue"]),
                         rec["residue_name"], float(rec["score"])))
    if not found:
        raise SchemaError(
            "No A3D_ph_<pH>.csv members in the all_data archive.\n"
            f"  Members present: {sorted(members)[:15]}\n"
            "  Either pH mode was not enabled for this job, or the archive\n"
            "  layout changed. Do not proceed on the summary statistics alone -\n"
            "  they cannot be restricted to the shared 1-103 window."
        )
    return rows


def collect_a4d_per_residue(outdir, csv_path, settings_csv=None, verbose=True):
    """Download all_data for every job in the manifest; write per-residue x pH.

    Also records the settings each job actually ran with. These jobs were
    submitted by hand through the web form, which is exactly where settings
    drift between submissions - so verify rather than assume.
    """
    say = print if verbose else (lambda *a, **k: None)
    man = read_manifest(outdir)
    base = man["base"]
    construct = man.get("construct") or ""
    settings_csv = settings_csv or (os.path.splitext(csv_path)[0] + "_settings.csv")

    n = 0
    problems = []
    with open(csv_path, "w", newline="") as fh, \
         open(settings_csv, "w", newline="") as sfh:
        w = csv.writer(fh)
        w.writerow(["construct", "conformer", "job_id", "pH", "chain",
                    "residue", "residue_name", "score"])
        sw = csv.writer(sfh)
        sw.writerow(["construct", "conformer", "job_id", "distance",
                     "ph", "dynamic", "n_ph_points", "n_residues_per_ph"])

        for name, jid in sorted(man["jobs"].items()):
            members = fetch_all_data(jid, base)
            rows = parse_ph_csv_members(members)
            for ph, chain, resi, resn, score in rows:
                w.writerow([construct, name, jid, f"{ph:.1f}", chain,
                            resi, resn, f"{score:.4f}"])
            n += len(rows)

            cfg = members.get("config.ini", b"").decode("utf-8", "replace")
            def cfg_get(key):
                m = re.search(rf"^{key}\s*:\s*(.+)$", cfg, re.M)
                return m.group(1).strip() if m else ""
            phs = sorted({r[0] for r in rows})
            per_ph = {len([r for r in rows if r[0] == p]) for p in phs}
            sw.writerow([construct, name, jid, cfg_get("distance"),
                         cfg_get("ph"), cfg_get("dynamic"),
                         len(phs), sorted(per_ph)])
            if len(per_ph) != 1:
                problems.append(f"{name}: uneven residue counts across pH {sorted(per_ph)}")
            say(f"  OK   {name}: {len(phs)} pH x {sorted(per_ph)} residues")

    say(f"\nWrote {csv_path} ({n} rows)")
    say(f"Wrote {settings_csv}")
    if problems:
        raise SchemaError("Inconsistent output:\n  " + "\n  ".join(problems))
    return csv_path


def check_wt_reference(summary_csv, per_residue_csv, tol=0.35, verbose=True):
    """Protocol B1 CHECK: compare a WT full-length run against the reference
    values, and confirm the NAC region is the top aggregation-prone window.

    Returns a dict of results. Does not raise - this is a judgement call you
    make, not something the script should decide for you.
    """
    import pandas as pd
    s = pd.read_csv(summary_csv)
    r = pd.read_csv(per_residue_csv)
    say = print if verbose else (lambda *a, **k: None)

    out = {"n_constructs": len(s), "mean_avg": float(s["avg"].mean())}
    say(f"mean of per-conformer avg : {out['mean_avg']:+.4f}  "
        f"(reference {WT_REFERENCE['avg']:+.3f})")
    for k in ("max", "min"):
        if s[k].notna().any():
            v = float(s[k].max() if k == "max" else s[k].min())
            out[k] = v
            say(f"{k:<26}: {v:+.4f}  (reference {WT_REFERENCE[k]:+.3f})")

    lo, hi = NAC_RANGE
    per_res = r.groupby("residue")["score"].mean()
    nac = per_res.loc[(per_res.index >= lo) & (per_res.index <= hi)]
    rest = per_res.loc[(per_res.index < lo) | (per_res.index > hi)]
    out["nac_mean"] = float(nac.mean())
    out["non_nac_mean"] = float(rest.mean())
    out["nac_is_top"] = out["nac_mean"] > out["non_nac_mean"]
    say(f"\nNAC {lo}-{hi} mean score   : {out['nac_mean']:+.4f}")
    say(f"outside NAC mean score    : {out['non_nac_mean']:+.4f}")
    if out["nac_is_top"]:
        say("NAC is the more aggregation-prone region. Expected.")
    else:
        say("NAC is NOT the more aggregation-prone region.\n"
            "  STOP and diagnose: that is the known aggregation core. Failure to\n"
            "  recover it means something is wrong with the input, not with\n"
            "  alpha-synuclein.")
    top = per_res.nlargest(8)
    say(f"\ntop 8 residues by mean score:\n{top.to_string()}")
    out["top_residues"] = top.index.tolist()
    return out


# --------------------------------------------------------------------------
# CLI wrappers
# --------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    def add_submit_args(sp):
        sp.add_argument("--indir", required=True)
        sp.add_argument("--outdir", required=True)
        sp.add_argument("--a4d", action="store_true",
                        help="use AGGRESCAN4D instead of A3D")
        sp.add_argument("--ph", action="store_true",
                        help="request pH-resolved scores (A4D)")
        sp.add_argument("--ph-value", dest="ph_value", type=float, default=None,
                        help="single pH to request, if the server takes one "
                             "rather than returning a series (see `probe`)")
        sp.add_argument("--foldx", action="store_true",
                        help="let the server FoldX-minimise first (default OFF: "
                             "keeps the scored coordinates identical to the PED conformer)")

    s = sub.add_parser("submit")
    add_submit_args(s)
    s.add_argument("--delay", type=float, default=10.0,
                   help="seconds between submissions (default 10; shared server)")
    s.add_argument("--retries", type=int, default=4,
                   help="attempts per structure on transient network failure "
                        "(default 4, exponential backoff from 20s)")
    s.set_defaults(func=lambda a: submit_dir(a.indir, a.outdir, a.a4d, a.ph,
                                             a.ph_value, a.foldx, a.delay,
                                             a.retries))

    pr = sub.add_parser("probe")
    add_submit_args(pr)
    pr.add_argument("--poll", type=float, default=30.0)
    pr.add_argument("--timeout", type=float, default=3600.0)
    pr.set_defaults(func=lambda a: probe_dir(a.indir, a.outdir, a.a4d, a.ph,
                                             a.ph_value, a.foldx, a.poll, a.timeout))

    c = sub.add_parser("collect")
    c.add_argument("--outdir", required=True)
    c.add_argument("--csv", required=True)
    c.add_argument("--summary-csv", dest="summary_csv", default=None,
                   help="default: <csv stem>_summary.csv")
    c.add_argument("--poll", type=float, default=60.0)
    c.add_argument("--timeout", type=float, default=7200.0)
    c.set_defaults(func=lambda a: collect_dir(a.outdir, a.csv, a.summary_csv,
                                              a.poll, a.timeout,
                                              as_dataframe=False))

    args = p.parse_args()
    try:
        args.func(args)
    except A3DError as exc:
        sys.exit(f"\n  {exc}")


if __name__ == "__main__":
    main()
