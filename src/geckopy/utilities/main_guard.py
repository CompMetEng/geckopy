"""Whether worker processes can be started from the script that is running.

``multiprocessing`` starts a worker with ``spawn`` (Windows, macOS) or with
``forkserver`` (Linux from Python 3.14), and the worker imports the main script
again before it runs its task. A script that starts workers at its top level,
without ``if __name__ == "__main__":``, therefore starts workers again from
inside a worker, which ``multiprocessing`` refuses.
"""
from __future__ import annotations

import multiprocessing

MAIN_GUARD_MESSAGE = (
    "the call starts worker processes, which import the main script again: put the call into a "
    'function and call that under `if __name__ == "__main__":` (a Jupyter notebook or an '
    "interactive session needs no guard)"
)


def importing_main() -> bool:
    """Whether this process is a worker that is importing the main script.

    ``multiprocessing`` marks such a process while it runs the script.
    """
    return bool(getattr(multiprocessing.current_process(), "_inheriting", False))


def check_main_guard(option: str) -> None:
    """Raise a ``RuntimeError`` when workers would be started from a script a worker is importing.

    Parameters
    ----------
    option
        The option that asks for the workers, named as in the message, such as ``"n_proc > 1"``.
    """
    if importing_main():
        raise RuntimeError(f"{option}: {MAIN_GUARD_MESSAGE}.")
