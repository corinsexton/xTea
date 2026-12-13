"""Start signal for a step process that the driver launched ahead of time.

run_xtea.py may start a step before the step it depends on has finished, so that the
step's input-independent setup (imports, run parameters, the repeat annotation load)
overlaps its predecessor. Such a process carries GATE_ENV in its environment and must
call wait_go() before it reads anything an earlier step writes. wait_go() blocks until
the driver writes one byte to the process's stdin; end of file (the driver gave up on
the step or died) ends the process without doing the step's work.

A process started without GATE_ENV (every direct x_TEA_main.py call) never waits.
"""
import os
import sys

GATE_ENV = "XTEA_STEP_GATE"
GO_BYTE = b"1"
# Set only on a gene step started ahead of time: a comma-separated list of chromosome names
# that the merged call list is expected to stay within. The step loads only their gene
# records and falls back to the full load when a call lies elsewhere.
GENE_CHRMS_ENV = "XTEA_GENE_CHRMS"

_passed = False


def wait_go():
    global _passed
    if _passed:
        return
    _passed = True
    if os.environ.get(GATE_ENV) != "stdin":
        return
    # Child processes (pools, bwa) must not wait again or hold the pipe.
    del os.environ[GATE_ENV]
    b = sys.stdin.buffer.read(1)
    fd = os.open(os.devnull, os.O_RDONLY)
    os.dup2(fd, 0)
    os.close(fd)
    if b != GO_BYTE:
        sys.stderr.write("step cancelled by the driver before it started\n")
        sys.exit(3)
