#!/usr/bin/env python3
"""Receipt gate for independently generated Julia-1.11.7 N10 cohorts."""
import argparse
import json
import sys
import check_fitzpatrick_sector_shard as shard

COHORT_STATES = {
    "coarse": {"00p": 48, "00m": 96, "10p": 48, "10m": 48, "20p": 48, "20m": 48, "11m": 24},
    "fine": {"00p": 64, "00m": 128, "10p": 64, "10m": 64, "20p": 64, "20m": 64, "11m": min(64, 24)},
}

def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("root"); parser.add_argument("cohort", choices=sorted(COHORT_STATES))
    parser.add_argument("tag", choices=sorted(shard.SECTORS)); parser.add_argument("snapshot")
    parser.add_argument("--output"); args = parser.parse_args(argv)
    try:
        result = shard.check(args.root, args.tag, args.snapshot, "sector/sector_receipts.csv", "sector.log",
                             require_cold=True, states=COHORT_STATES[args.cohort][args.tag], julia_version="1.11.7")
        result.update(cohort=args.cohort, scope=f"fixed-coupling N10 {args.cohort}-sector integrity gate only")
        if args.output: shard.publish_json(args.output, result)
        print(json.dumps(result, sort_keys=True)); return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"sector_gate_passed": False, "physical_accepted": False, "error": str(exc)}, sort_keys=True)); return 1

if __name__ == "__main__": sys.exit(main())
