"""Compatibility imports for notebooks using the historical ``maxium`` typo.

The implementation lives only in ``TOVsolver.maximum_central_density``.
New code should import ``maximum_central_density`` from that module.
"""

from TOVsolver.maximum_central_density import maximum_central_density

maxium_central_density = maximum_central_density

__all__ = ["maxium_central_density", "maximum_central_density"]
