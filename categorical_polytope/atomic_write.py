"""
Replace a file in one step, so a crash or a reader never sees half of it.

Windows refuses to replace a file while any other program has it open, even just
to read it (WinError 5, "Access is denied"). Virus scanners open files moments
after they are written, and this project's own processes read each other's state,
so a sound save can be refused for a few milliseconds. That is waited out here;
a refusal that outlasts the wait is raised.

Stdlib only.
"""

from __future__ import annotations

import os
import time
from contextlib import suppress
from pathlib import Path

#: Seconds to wait after each refusal, about five in total. The refusals measured
#: while writing this mostly cleared within 0.05 s; the longest took 1.25 s.
RETRY_WAITS = tuple(0.01 * 2**n for n in range(9))


def write_text_atomic(path: Path, text: str) -> None:
    """Write `text` to `path`, or raise and leave the old file as it was."""
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    try:
        tmp.write_text(text, encoding="utf-8")
        for wait in RETRY_WAITS:
            try:
                os.replace(tmp, path)
                return
            except PermissionError:
                time.sleep(wait)
        os.replace(tmp, path)
    except BaseException:
        with suppress(OSError):
            tmp.unlink()
        raise
