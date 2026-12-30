"""Run from the repository root. See docs/peak.md."""
import argparse
import csv
import hashlib
import itertools
import math
import os
from pathlib import Path
import platform
import signal
import sys
import tempfile

MIB = 1024**2
INT = 2**31 - 1


def estimate(n, p, stored, width):
    # Admission heuristic in bytes; charge dense outputs even on sparse inputs.
    inputs = 24 * stored * p
    output = 12 * n * p
    return (512 * MIB + 4 * inputs + 4 * output + 128 * n * width
            + 1024 * (n + p) + 4096 * math.ceil(p / width))


def kill_and_reap(pid):
    # wait4 may already have reaped the child when Python handles the signal.
    # Check ownership first, and reap even if the worker exits during cleanup.
    try:
        if os.waitpid(pid, os.WNOHANG)[0] == 0:
            try:
                os.kill(pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            os.waitpid(pid, 0)
    except ChildProcessError:
        pass


def measure(argv, log):
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", TZ="UTC")
    actions = [(os.POSIX_SPAWN_OPEN, 1, str(log), os.O_WRONLY | os.O_CREAT |
                os.O_TRUNC, 0o600)]
    # Defer cancellation until we own the PID, but don't mask it in R.
    signals = {signal.SIGINT, signal.SIGTERM}
    previous = signal.pthread_sigmask(signal.SIG_BLOCK, signals)
    pid = None
    try:
        pid = os.posix_spawnp(argv[0], argv, env, file_actions=actions, setsigmask=previous)
        signal.pthread_sigmask(signal.SIG_SETMASK, previous)
        _, status, usage = os.wait4(pid, 0)
    except BaseException:
        if pid is not None:
            signal.pthread_sigmask(signal.SIG_BLOCK, signals)
            kill_and_reap(pid)
        raise
    finally:
        signal.pthread_sigmask(signal.SIG_SETMASK, previous)
    return status, usage.ru_maxrss * (1024 if sys.platform == "linux" else 1)


def read_result(log):
    elapsed, nnz, r, matrix = log.read_text().strip().split("\t")
    return dict(elapsed_s=float(elapsed), output_nnz=int(nnz), R=r, Matrix=matrix)


def equal(left, right):
    with left.open("rb") as a, right.open("rb") as b:
        while True:
            chunk = a.read(MIB)
            if chunk != b.read(MIB):
                return False
            if not chunk:
                return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seurat", type=Path)
    parser.add_argument("--rows", type=int, default=10000)
    parser.add_argument("--features", type=int, default=400)
    parser.add_argument("--density", type=float, nargs="+", default=[.05, .95])
    parser.add_argument("--repeat-rate", type=float, nargs="+", default=[0, .75])
    parser.add_argument("--width", type=int, nargs="+", default=[16, 100])
    parser.add_argument("--trials", type=int, default=1)
    parser.add_argument("--budget-mib", required=True, type=int)
    parser.add_argument("--plan", action="store_true")
    args = parser.parse_args()
    n, p = args.rows, args.features
    if sys.platform not in ("linux", "darwin"):
        parser.error("requires Linux or macOS")
    if not (1 <= n < INT and 2 <= p < INT and 1 <= args.trials < INT - 42
            and args.budget_mib > 0 and all(0 < x <= 1 for x in args.density)
            and all(0 <= x < 1 for x in args.repeat_rate)
            and all(0 < w < p for w in args.width)):
        parser.error("invalid dimensions, trial count, budget, fraction or shard width")
    source = args.seurat / "R" / "integration.R"
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    worker = Path(__file__).with_suffix(".R")
    fields = ("platform source_sha256 rows features density repeat_rate stored_per_col "
              "distinct_per_side seed method requested_width effective_width shards "
              "budget_mib estimated_bytes status peak_rss_bytes elapsed_s output_nnz "
              "R Matrix equality").split()
    writer = csv.DictWriter(sys.stdout, fields)
    writer.writeheader()
    failed = False
    grid = itertools.product(args.density, args.repeat_rate, range(args.trials))
    for density, rate, trial in grid:
        stored = max(1, round(n * density))
        distinct = max(1, round(n * (1 - rate)))
        seed = 42 + trial
        with tempfile.TemporaryDirectory() as tmp:
            reference = Path(tmp) / "direct.rds"
            candidate = Path(tmp) / "shard.rds"
            have_reference = False
            for w in [0] + args.width:
                width = min(w, max(1, 64000000 // n)) if w else p
                predicted = estimate(n, p, stored, width)
                row = dict(platform=platform.platform(), source_sha256=digest,
                           rows=n, features=p, density=density, repeat_rate=rate,
                           stored_per_col=stored, distinct_per_side=distinct, seed=seed,
                           method="sharded" if w else "direct", requested_width=w or "",
                           effective_width=width, shards=math.ceil(p / width),
                           budget_mib=args.budget_mib, estimated_bytes=predicted,
                           equality="unchecked")
                if n * p > INT or 2 * n * (w or p) > INT:
                    row["status"] = "skip_index"
                elif predicted > args.budget_mib * MIB:
                    row["status"] = "skip_budget"
                elif args.plan:
                    row["status"] = "planned"
                else:
                    dest = candidate if w else reference
                    argv = list(map(str, ["Rscript", "--vanilla", worker, source,
                                          n, p, stored, distinct, w, seed, dest]))
                    try:
                        log = Path(tmp) / "stdout"
                        status, rss = measure(argv, log)
                        # Keep the OS peak even if the worker or its report failed.
                        row["peak_rss_bytes"] = rss
                        if status or rss <= 0:
                            raise RuntimeError(f"worker wait status {status}, RSS {rss}")
                        row.update(read_result(log))
                        row["status"] = "measured"
                        if not w:
                            have_reference = True
                            row["equality"] = "reference"
                        elif have_reference:
                            same = equal(reference, candidate)
                            row["equality"] = "pass" if same else "FAIL"
                            failed |= not same
                    except (OSError, RuntimeError, ValueError) as error:
                        print(error, file=sys.stderr)
                        row["status"] = "error"
                        failed = True
                writer.writerow(row)
                sys.stdout.flush()
                if row.get("peak_rss_bytes", 0) > args.budget_mib * MIB:
                    print("Observed RSS exceeded estimate-based budget; stopping", file=sys.stderr)
                    return 1
    return int(failed)


def terminate(signum, frame):
    # Like SIGINT's KeyboardInterrupt, unwind the worker and temporary directory.
    raise SystemExit(128 + signum)


if __name__ == "__main__":
    signal.signal(signal.SIGINT, signal.default_int_handler)
    signal.signal(signal.SIGTERM, terminate)
    sys.exit(main())
