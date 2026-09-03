"""Run a physicell_py script in a subprocess, and don't let its known
crash-at-exit bug (see README.md's "Known issue" section) look like a real
failure.

Every crash investigated so far happens strictly AFTER the script's own
logic has already finished and produced correct output -- during Python
interpreter shutdown, with no traceback. So the crash's exit code
(SIGSEGV/SIGKILL) is not a reliable signal of whether the *work* succeeded.
The one reliable signal is whether the worker script itself reached its own
end: it must print DONE_MARKER as the very last thing it does, after all
real work and output. If that marker is in stdout, the run is treated as a
success no matter what the process's exit code was. If it's missing, that's
a real failure (crashed or hung before finishing its own work) and is
reported as one.

Usage:
    python run_isolated.py <script.py> [args...]
"""
import subprocess
import sys

DONE_MARKER = "__PHYSICELL_RUN_COMPLETE__"


def run_isolated(script_path: str, *args: str, timeout: float | None = None) -> str:
    """Run script_path in a subprocess and return its stdout on success.

    Raises RuntimeError if DONE_MARKER never appeared in stdout -- i.e. the
    script's own work didn't finish, whether that's because of a Python
    exception, a crash before completion, a hang (timeout), or anything
    else. A crash *after* DONE_MARKER appears is not raised -- that's
    exactly the known, already-completed-work case this wrapper exists to
    ignore.
    """
    proc = subprocess.run(
        [sys.executable, script_path, *args],
        capture_output=True, text=True, timeout=timeout,
    )

    if DONE_MARKER not in proc.stdout:
        raise RuntimeError(
            f"{script_path} did not complete (exit code {proc.returncode}, "
            f"marker missing -- this is a real failure, not the known "
            f"crash-at-exit noise):\n--- stdout ---\n{proc.stdout}\n"
            f"--- stderr ---\n{proc.stderr}"
        )

    if proc.returncode != 0:
        print(
            f"[run_isolated] {script_path} exited with code {proc.returncode} "
            f"after completing its work (known crash-at-exit -- ignoring)",
            file=sys.stderr,
        )

    return proc.stdout


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(f"usage: {sys.argv[0]} <script.py> [args...]", file=sys.stderr)
        sys.exit(1)

    output = run_isolated(sys.argv[1], *sys.argv[2:])
    print(output, end="")
