# ab-Initio Configuration Sampling tool kit (abICS)
# Copyright (C) 2019- The University of Tokyo
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see http://www.gnu.org/licenses/.

import os
import shutil
import unittest
import tempfile
import subprocess
from pathlib import Path

from abics.applications.latgas_abinitio_interface.run_base_mpi import _relative_to, _spawn_wrapper, _wait_spawn_status


class TestRelativeTo(unittest.TestCase):
    def test_path_inside_directory_becomes_relative(self):
        rundir = os.path.abspath(os.path.join("work", "0", "output"))
        arg = os.path.join(rundir, "met.dat")
        self.assertEqual(_relative_to(arg, rundir), "met.dat")

    def test_trailing_separator_on_directory(self):
        rundir = os.path.abspath(os.path.join("work", "0", "output"))
        arg = os.path.join(rundir, "met.dat")
        self.assertEqual(_relative_to(arg, rundir + os.sep), "met.dat")

    def test_path_outside_directory_is_kept(self):
        rundir = os.path.abspath(os.path.join("work", "0", "output"))
        arg = os.path.abspath(os.path.join("work", "1", "output", "met.dat"))
        self.assertEqual(_relative_to(arg, rundir), arg)

    def test_sibling_with_common_prefix_is_kept(self):
        rundir = os.path.abspath(os.path.join("work", "out"))
        arg = os.path.abspath(os.path.join("work", "output", "met.dat"))
        self.assertEqual(_relative_to(arg, rundir), arg)

    def test_non_path_arguments_are_kept(self):
        rundir = os.path.abspath("work")
        self.assertEqual(_relative_to("-nt", rundir), "-nt")
        self.assertEqual(_relative_to("1", rundir), "1")


class TestSpawnWrapper(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix="abics test ")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.rundir = self.root / "run dir"
        self.rundir.mkdir()
        self.statusdir = self.rundir / "new status"
        self.statusdir.mkdir()

    def run_wrapper(self, solver, args, rundir=None):
        command = _spawn_wrapper(solver, args, str(rundir or self.rundir), str(self.statusdir))
        return subprocess.run(["/bin/sh", "-c", command], capture_output=True)

    def test_relative_input_and_multiple_children(self):
        solver = self.root / "my solver"
        solver.write_text('#!/bin/sh\n[ "$1" = "input file" ] && [ -f "$1" ]\n')
        solver.chmod(0o755)
        arg = self.rundir / "input file"
        arg.touch()
        (self.rundir / "abacus_solver_finished").write_text("0")
        self.assertEqual(self.run_wrapper(str(solver), [str(arg)]).returncode, 0)
        with self.assertRaises(TimeoutError):
            _wait_spawn_status([str(self.statusdir)], 2, timeout=0)
        self.assertEqual(self.run_wrapper(str(solver), [str(arg)]).returncode, 0)
        _wait_spawn_status([str(self.statusdir)], 2, timeout=0)
        self.assertEqual(len(list(self.statusdir.glob("*.done"))), 2)

    def test_failed_solver_and_failed_cd(self):
        self.assertNotEqual(self.run_wrapper(shutil.which("false"), []).returncode, 0)
        with self.assertRaisesRegex(RuntimeError, "status 1"):
            _wait_spawn_status([str(self.statusdir)], 2, timeout=0)
        for f in self.statusdir.glob("*.done"):
            f.unlink()
        self.assertNotEqual(self.run_wrapper(shutil.which("true"), [], self.root / "absent").returncode, 0)
        with self.assertRaises(RuntimeError):
            _wait_spawn_status([str(self.statusdir)], 1, timeout=0)

    def test_progress_runs_until_all_children_complete(self):
        calls = []
        def progress():
            calls.append(1)
            (self.statusdir / f"child{len(calls)}.done").write_text("0")
        _wait_spawn_status([str(self.statusdir)], 2, timeout=1,
                           poll_interval=0.001, progress=progress)
        self.assertEqual(len(calls), 2)

    def test_partial_status_is_not_complete(self):
        (self.statusdir / "unfinished").write_text("0")
        with self.assertRaises(TimeoutError):
            _wait_spawn_status([str(self.statusdir)], 1, timeout=0)


if __name__ == "__main__":
    unittest.main()
