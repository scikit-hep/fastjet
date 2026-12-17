fastjet.contrib
===============

.. currentmodule:: fastjet.contrib

Every class here is a frozen dataclass whose arguments mirror the C++ class of the
same name in ``fastjet::contrib``. Calling an instance on an Awkward or
dask-awkward Array of jet constituents applies it to every jet; see
:doc:`contrib` for the inputs and outputs.

N-subjettiness
--------------

.. autoclass:: Nsubjettiness

.. autoclass:: NsubjettinessRatio

Axes definitions
~~~~~~~~~~~~~~~~

Optional ``R0`` arguments default to ``None``, which stands for
``fastjet::JetDefinition::max_allowable_R``, the C++ default. ``Manual_Axes`` and
``OnePass_Manual_Axes`` are not available, because they need axes from the user.

.. autoclass:: AxesDefinition

.. autoclass:: KT_Axes
.. autoclass:: CA_Axes
.. autoclass:: AntiKT_Axes
.. autoclass:: HalfKT_Axes
.. autoclass:: WTA_KT_Axes
.. autoclass:: WTA_CA_Axes
.. autoclass:: WTA_HalfKT_Axes
.. autoclass:: GenKT_Axes
.. autoclass:: WTA_GenKT_Axes
.. autoclass:: GenET_GenKT_Axes
.. autoclass:: OnePass_KT_Axes
.. autoclass:: OnePass_CA_Axes
.. autoclass:: OnePass_AntiKT_Axes
.. autoclass:: OnePass_HalfKT_Axes
.. autoclass:: OnePass_WTA_KT_Axes
.. autoclass:: OnePass_WTA_CA_Axes
.. autoclass:: OnePass_WTA_HalfKT_Axes
.. autoclass:: OnePass_GenKT_Axes
.. autoclass:: OnePass_WTA_GenKT_Axes
.. autoclass:: OnePass_GenET_GenKT_Axes
.. autoclass:: MultiPass_Axes
.. autoclass:: Comb_GenKT_Axes
.. autoclass:: Comb_WTA_GenKT_Axes
.. autoclass:: Comb_GenET_GenKT_Axes

Measure definitions
~~~~~~~~~~~~~~~~~~~

``NormalizedMeasure``, ``UnnormalizedMeasure``, ``NormalizedCutoffMeasure`` and
``UnnormalizedCutoffMeasure`` take a keyword-only ``measure_type``, the C++
``DefaultMeasureType``: ``"pt_R"`` (the default), ``"E_theta"``, ``"lorentz_dot"``
or ``"perp_lorentz_dot"``.

.. autoclass:: MeasureDefinition

.. autoclass:: NormalizedMeasure
.. autoclass:: UnnormalizedMeasure
.. autoclass:: NormalizedCutoffMeasure
.. autoclass:: UnnormalizedCutoffMeasure
.. autoclass:: ConicalMeasure
.. autoclass:: OriginalGeometricMeasure
.. autoclass:: ModifiedGeometricMeasure
.. autoclass:: ConicalGeometricMeasure
.. autoclass:: XConeMeasure

Energy correlation functions
----------------------------

Every energy correlator takes two keyword-only options:

* ``measure``: ``"pt_R"`` (the default), ``"E_theta"`` or ``"E_inv"``, the C++
  ``EnergyCorrelator::Measure``;
* ``strategy``: ``"storage_array"`` (the default) or ``"slow"``, the C++
  ``EnergyCorrelator::Strategy``.

Below, ECF(N, beta) is the N-point energy correlation function computed by
``EnergyCorrelator``, and ECFG(angles, N, beta) the generalized correlator computed by
``EnergyCorrelatorGeneralized``, which uses momentum fractions and so is
dimensionless.

.. autoclass:: EnergyCorrelator
.. autoclass:: EnergyCorrelatorRatio
.. autoclass:: EnergyCorrelatorDoubleRatio
.. autoclass:: EnergyCorrelatorC1
.. autoclass:: EnergyCorrelatorC2
.. autoclass:: EnergyCorrelatorD2
.. autoclass:: EnergyCorrelatorGeneralized
.. autoclass:: EnergyCorrelatorGeneralizedD2
.. autoclass:: EnergyCorrelatorNseries
.. autoclass:: EnergyCorrelatorN2
.. autoclass:: EnergyCorrelatorN3
.. autoclass:: EnergyCorrelatorMseries
.. autoclass:: EnergyCorrelatorM2
.. autoclass:: EnergyCorrelatorCseries
.. autoclass:: EnergyCorrelatorUseries
.. autoclass:: EnergyCorrelatorU1
.. autoclass:: EnergyCorrelatorU2
.. autoclass:: EnergyCorrelatorU3

Grooming
--------

.. autoclass:: SoftDrop
