.. _TOV_solving:

Solve TOV Equation
=====================

Function to solve the TOV equation from EOS equation of state given by user.

Maximum central density
-----------------------

Import the maximum-mass search using the corrected spelling:

.. code-block:: python

   from TOVsolver.maximum_central_density import maximum_central_density

``TOVsolver/maxium_central_density.py`` is a compatibility module for existing
notebooks that use the historical typo. Both names refer to the same function;
there is only one implementation in ``maximum_central_density.py``.

The search refines a five-point logarithmic density bracket and returns the
central density in g/cm3, mass in solar masses, and radius in km for the same
stellar solution. It does not exhaustively search arbitrarily narrow or
disconnected stable branches.

Stellar structure equations
---------------------------

.. automodule:: TOVsolver.solver_code
   :members:
