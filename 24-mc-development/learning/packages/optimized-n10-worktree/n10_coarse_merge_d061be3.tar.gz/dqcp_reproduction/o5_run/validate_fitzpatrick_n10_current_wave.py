#!/usr/bin/env python3
"""Read-only identity checker for the already-running N10 resolution wave."""
import argparse
import hashlib
from pathlib import Path

from fitzpatrick_n10_cohort_contract import COHORT_STATES, JOB_IDS, SECTOR_TAGS


WAVE_TAG = "b5d7c7f49b076610"
def marker_digest(path):
    path = Path(path)
    marker = Path(str(path) + ".complete.sha256")
    if path.is_symlink() or marker.is_symlink() or not path.is_file() or not marker.is_file():
        raise ValueError("missing or linked source-wave authorization")
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if marker.read_text(encoding="ascii").strip() != actual:
        raise ValueError("source-wave authorization marker mismatch")
    return actual


def parse_jobs(path):
    rows = [line.split("\t") for line in Path(path).read_text(encoding="utf-8").splitlines() if line]
    expected = {(cohort, tag) for cohort in COHORT_STATES for tag in SECTOR_TAGS}
    found = {}
    for row in rows:
        if len(row) != 5:
            raise ValueError("current jobs.tsv must have five tab-separated fields")
        cohort, tag, job_id, node, memory = row
        if (cohort, tag) not in expected or not job_id.isdigit() or not node or not memory:
            raise ValueError("malformed current jobs.tsv row")
        if (cohort, tag) in found or job_id != JOB_IDS[cohort][tag]:
            raise ValueError("current jobs.tsv identity mismatch")
        found[(cohort, tag)] = job_id
    if set(found) != expected:
        raise ValueError("current jobs.tsv lacks exact fourteen identities")
    return found


def verify_pre_release(pre_release, jobs, operations, expected_digest):
    pre_release = Path(pre_release)
    if pre_release.is_symlink() or not pre_release.is_file():
        raise ValueError("missing or linked source-wave pre-release manifest")
    if hashlib.sha256(pre_release.read_bytes()).hexdigest() != expected_digest:
        raise ValueError("source-wave pre-release digest mismatch")
    entries = {}
    for line in pre_release.read_text(encoding="utf-8").splitlines():
        parts = line.split(maxsplit=1)
        if (len(parts) != 2 or len(parts[0]) != 64
                or any(c not in "0123456789abcdef" for c in parts[0])):
            raise ValueError("malformed source-wave pre-release row")
        path = Path(parts[1].lstrip("*"))
        if path in entries or path.is_symlink() or not path.is_file():
            raise ValueError("missing, linked, or duplicate pre-release artifact")
        if hashlib.sha256(path.read_bytes()).hexdigest() != parts[0]:
            raise ValueError("source-wave pre-release artifact drift")
        entries[path] = parts[0]
    jobs = Path(jobs).resolve(strict=True)
    control = jobs.parent
    operations = Path(operations).resolve(strict=True)
    expected = {jobs, operations}
    expected.update(
        (control / f"effective_{cohort}_{tag}.{suffix}").resolve(strict=True)
        for cohort in ("coarse", "fine")
        for tag in SECTOR_TAGS
        for suffix in ("scontrol", "gate")
    )
    actual = {path.resolve(strict=True) for path in entries}
    if actual != expected:
        raise ValueError("source-wave pre-release manifest is not the exact authorized evidence set")


def check(jobs, authorization, pre_release, operations):
    jobs_path = Path(jobs)
    jobs = parse_jobs(jobs_path)
    marker_digest(authorization)
    rows = [line.split("\t") for line in Path(authorization).read_text(encoding="utf-8").splitlines() if line]
    if len(rows) != 15 or len(rows[0]) != 2 or rows[0][0] != "pre_release_sha256":
        raise ValueError("current wave authorization header mismatch")
    if len(rows[0][1]) != 64 or any(c not in "0123456789abcdef" for c in rows[0][1]):
        raise ValueError("current wave authorization digest malformed")
    verify_pre_release(pre_release, jobs_path, operations, rows[0][1])
    authorizations = {}
    for row in rows[1:]:
        if len(row) != 3:
            raise ValueError("current wave authorization row malformed")
        cohort, tag, job_id = row
        if (cohort, tag) in authorizations or jobs.get((cohort, tag)) != job_id:
            raise ValueError("current wave authorization/job mismatch")
        authorizations[(cohort, tag)] = job_id
    if set(authorizations) != set(jobs):
        raise ValueError("current wave authorization lacks exact fourteen identities")
    return {"wave_tag": WAVE_TAG, "job_count": len(jobs), "jobs": jobs}


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("jobs", type=Path)
    parser.add_argument("authorization", type=Path)
    parser.add_argument("pre_release", type=Path)
    parser.add_argument("operations", type=Path)
    args = parser.parse_args(argv)
    try:
        result = check(args.jobs, args.authorization, args.pre_release, args.operations)
        print(f"current_wave_passed=true wave_tag={result['wave_tag']} job_count={result['job_count']}")
        return 0
    except (OSError, ValueError) as exc:
        print(f"current_wave_passed=false error={exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
