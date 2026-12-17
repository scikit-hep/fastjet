Jet Substructure (fastjet-contrib)
==================================

``fastjet.contrib`` gives array-at-a-time access to jet substructure tools from
`fastjet-contrib <https://fastjet.hepforge.org/contrib/>`__:

* **N-subjettiness**: ``Nsubjettiness``, ``NsubjettinessRatio``, with the axes
  definitions (``KT_Axes``, ``WTA_KT_Axes``, ``OnePass_KT_Axes``, ...) and
  measure definitions (``NormalizedMeasure``, ``UnnormalizedMeasure``, ...).
* **Energy correlation functions**: ``EnergyCorrelator``,
  ``EnergyCorrelatorRatio``, ``EnergyCorrelatorDoubleRatio``, ``C1``/``C2``/``D2``,
  the generalized ``EnergyCorrelatorGeneralized`` and ``EnergyCorrelatorGeneralizedD2``,
  and the ``N``/``M``/``U`` series (``EnergyCorrelatorN2``, ``EnergyCorrelatorM2``,
  ``EnergyCorrelatorU1``, ...).
* **Grooming**: ``SoftDrop``.

The class names match the C++ classes in ``fastjet::contrib``, and the numerical
arguments come in the same order, so the
`contrib documentation <https://fastjet.hepforge.org/contrib/>`__ applies. Options
that are enums in C++ are keyword-only strings named after the enum value:
``measure_type`` of the default N-subjettiness measures, ``measure`` and ``strategy``
of the energy correlators, and SoftDrop's ``symmetry_measure`` and
``recursion_choice``. SoftDrop's ``mu_cut`` and ``mode`` are keyword-only too. For example, C++
``EnergyCorrelatorC2(1.0, EnergyCorrelator::E_theta)`` is
``EnergyCorrelatorC2(1.0, measure="E_theta")`` here.

Usage
-----

Create an object, then call it on jet constituents. The constituents can come from
``ClusterSequence.constituents``, or from anywhere else, such as the PF candidates
of NanoAOD jets: ::

	import fastjet
	from fastjet import contrib

	jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.8)
	cluster = fastjet.ClusterSequence(particles, jetdef)
	jets = cluster.constituents(min_pt=200)  # events -> jets -> constituents

	axes = contrib.OnePass_KT_Axes()
	measure = contrib.NormalizedMeasure(beta=1.0, R0=0.8)
	tau21 = contrib.NsubjettinessRatio(2, 1, axes, measure)(jets)  # events -> jets

	groomed = contrib.SoftDrop(beta=0.0, symmetry_cut=0.1, R0=0.8)(jets)
	groomed.mass                # the soft-drop mass (with vector registered)
	groomed.symmetry            # z_g
	groomed.delta_R             # R_g
	groomed.constituents        # the constituents SoftDrop kept, with all their fields

	n2 = contrib.EnergyCorrelatorN2(beta=1.0)(groomed.constituents)

Inputs and outputs
------------------

The input is an Awkward Array in which each innermost list holds the constituents
of one jet. The constituents are records with ``px``, ``py``, ``pz`` and ``E``,
given as fields or through a behavior such as vector's ``Momentum4D``. Any outer
dimensions, such as events, and any missing jets are kept in the result:

* jet functions (``Nsubjettiness``, ``EnergyCorrelator*``) give one ``float64`` per
  jet, and NaN for a jet without constituents;
* ``SoftDrop`` gives one record per jet (named ``Momentum4D``) with the groomed
  ``px``, ``py``, ``pz``, ``E``, the ``delta_R``, ``symmetry`` and ``mu`` of the
  branching that passed (-1 when only one constituent is left, as in C++), and the
  kept ``constituents``. A jet without constituents gives NaN in every number
  field (so a NaN mass) and no constituents. With ``mode="tagging"`` (C++
  ``set_tagging_mode()``), a jet in which no branching passes fails and gives the
  same NaN result; the default ``mode="grooming"`` keeps its last constituent.

A flat array of constituents is treated as a single jet and gives a single result.

A collection of jets is refused with a ``TypeError``: records whose name or coffea
``collection_name`` ends in ``Jet`` or ``Jets`` (optionally followed by a size such
as ``AK8``), such as ``events.Jet``, ``events.FatJet`` or ``events.GenJet``. Pass
their constituents instead, for example ``events.Jet.constituents.pf`` in PFNano.
Jets from ``ClusterSequence.inclusive_jets()`` are ``Momentum4D`` records like
constituents, so they are not recognized. Every other list of momentum records in
the input is taken as a jet's constituents, including the other fields of a record:
an ``electrons`` field next to ``jets`` gives one value per event.

Dask
----

Calling an object on a ``dask_awkward.Array`` returns a lazy array, computed
partition by partition. Only the ``px``, ``py``, ``pz`` and ``E`` columns (and the
fields you later read from ``SoftDrop`` constituents) are loaded. The objects are
frozen dataclasses, so they can be pickled and sent to distributed workers.
