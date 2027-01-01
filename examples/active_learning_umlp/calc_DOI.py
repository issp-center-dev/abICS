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
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see http://www.gnu.org/licenses/.

from functools import lru_cache
from pathlib import Path

from pymatgen.core import Structure
from abics.applications.latgas_abinitio_interface import naive_matcher


@lru_cache(maxsize=None)
def _mg_sites(repeats):
    normal = Structure.from_file(Path(__file__).with_name("MgAl2O4.vasp"))
    if repeats > 1:
        normal.make_supercell([repeats] * 3)
    return Structure.from_sites([site for site in normal if site.species_string == "Mg"])


def _inversion(structure, repeats):
    # Only the tetrahedral sites of normal spinel enter the denominator.
    mapping = naive_matcher.naive_mapping(_mg_sites(repeats), structure)
    return sum(structure[i].species_string == "Al" for i in mapping) / len(mapping)


def calc_DOI(structure):
    return _inversion(structure, 1)


def calc_DOI_2x2x2(structure):
    return _inversion(structure, 2)
