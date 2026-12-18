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
import unittest

from abics.applications.latgas_abinitio_interface.run_base_mpi import _relative_to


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


if __name__ == "__main__":
    unittest.main()
