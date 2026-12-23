"""Tests for the main-guard check of the calls that start worker processes."""
import multiprocessing

import pytest

from geckopy.utilities.main_guard import check_main_guard, importing_main


def test_a_process_that_is_not_importing_the_main_script_passes():
    assert importing_main() is False
    check_main_guard("n_proc > 1")


def test_a_worker_that_imports_the_main_script_is_refused(monkeypatch):
    monkeypatch.setattr(
        multiprocessing.current_process(), "_inheriting", True, raising=False,
    )
    assert importing_main() is True
    with pytest.raises(RuntimeError, match=r"n_proc > 1: .*__main__"):
        check_main_guard("n_proc > 1")
