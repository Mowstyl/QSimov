'''
QSimov SPHERIC connector.
Copyright (C) 2026  Fernando Cuartero Gómez

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
'''

"""Spheric core: generalised Bloch-sphere model for N entangled qubits.

Drop-in replacement for the doki core.  The implementation lives in the
separate package ``spheric-qsimov`` (import name ``spheres``); this module
only re-exports its doki-compatible interface.

Usage:
    import qsimov as qj
    from qsimov.cores import sdoki
    s = qj.QSystem(3, doki=sdoki)
    qj.connectors.qsimovapi.execute(circuit, core="SPHERIC")

Install with:  pip install spheric-qsimov   (or  pip install qsimov[spheric])
"""

# Note from Mowstyl: this module has been made with AI and is currently a proof of concept.
# A new version written and tested by humans is currently in developement.
# This core should work and has passed all the tests we performed, it just doesn't comply with
# the standards I set for this project regarding organization and such.

try:
    from spheres.qsimov_core import *          # noqa: F401,F403
    from spheres.qsimov_core import SphericRegistry  # noqa: F401
except ImportError as ex:  # pragma: no cover
    raise ImportError("The Spheric core needs the 'spheric-qsimov' package: "
                      "pip install spheric-qsimov") from ex
