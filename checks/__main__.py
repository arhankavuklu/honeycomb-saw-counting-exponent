"""Run the checks from the repository root with python -m checks."""

import argparse
import os

# Set thread counts before importing numerical libraries. These problems
# are small and their documented reference runs use one BLAS thread.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

from . import asymptotics, bethe, determinant, link, slopes, spin, tagged_polynomial, walks, width_amplitudes


def main():
    commands = {}
    for suite in (spin, link, bethe, determinant, asymptotics, slopes, tagged_polynomial, walks, width_amplitudes):
        for name, check in suite.CHECKS.items():
            if name in commands:
                raise RuntimeError(f"Duplicate check name {name}")
            commands[name] = check

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", nargs="?", choices=["all", *sorted(commands)])
    parser.add_argument("--list", action="store_true", help="list the check names")
    args = parser.parse_args()
    if args.list:
        print("\n".join(sorted(commands)))
        return
    if args.name is None:
        parser.error("choose a check name, all, or --list")
    if not __debug__:
        parser.error("run Python without -O so assertion checks are enabled")
    if args.name == "all":
        for name in sorted(commands):
            print(f"\n[{name}]", flush=True)
            commands[name]()
        print(f"\n{len(commands)} checks passed.")
    else:
        commands[args.name]()


if __name__ == "__main__":
    main()
