#!/usr/bin/env python3
"""Run a command, echo its output, and fail unless the command exits with 0
and its output matches every --expect regular expression.

Unlike the CTest PASS_REGULAR_EXPRESSION property, this checks the exit code
too, and requires all the expressions to match rather than any one of them.

Usage: run_and_expect.py --expect REGEX [--expect REGEX ...] -- command [args ...]
"""

import argparse
import re
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--expect",
        action="append",
        default=[],
        metavar="REGEX",
        help="regular expression some output line must match (repeatable)",
    )
    parser.add_argument("command", nargs=argparse.REMAINDER, help="command to run, after --")
    args = parser.parse_args()

    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("no command given")

    proc = subprocess.run(
        command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace"
    )
    sys.stdout.write(proc.stdout)
    sys.stdout.flush()

    failed = False
    if proc.returncode != 0:
        print(f"run_and_expect: command exited with code {proc.returncode}")
        failed = True
    for pattern in args.expect:
        if not re.search(pattern, proc.stdout, re.MULTILINE):
            print(f"run_and_expect: no output line matches {pattern!r}")
            failed = True
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
