Jet Substructure (fastjet-contrib)
==================================

``fastjet.contrib`` computes jet substructure observables from
`fastjet-contrib <https://fastjet.hepforge.org/contrib/>`__ for whole Awkward Arrays
(or dask-awkward arrays) of jets at once:

* **N-subjettiness**: ``Nsubjettiness`` and ``NsubjettinessRatio``, with every axes
  definition except the manual ones (``KT_Axes``, ``WTA_KT_Axes``,
  ``OnePass_KT_Axes``, ``MultiPass_Axes``, ...) and every measure definition
  (``NormalizedMeasure``, ``UnnormalizedMeasure``, ``ConicalGeometricMeasure``,
  ``XConeMeasure``, ...).
* **Energy correlation functions**: ``EnergyCorrelator``,
  ``EnergyCorrelatorRatio``, ``EnergyCorrelatorDoubleRatio``, ``C1``/``C2``/``D2``,
  the generalized ``EnergyCorrelatorGeneralized`` and
  ``EnergyCorrelatorGeneralizedD2``, and the ``N``, ``M``, ``C`` and ``U`` series
  (``EnergyCorrelatorN2``, ``EnergyCorrelatorM2``, ``EnergyCorrelatorU1``, ...).
* **Grooming**: ``SoftDrop``, which returns the groomed jets together with their
  z_g, R_g and constituents.

Every class and its arguments are listed in the :doc:`contrib_reference`.

Quick start
-----------

Build an object with the parameters of the observable, then call it on jet
constituents. The constituents can come from ``ClusterSequence.constituents``, or
from anywhere else, such as the PF candidates stored with NanoAOD jets: ::

    import fastjet
    import vector
    from fastjet import contrib

    vector.register_awkward()  # for .pt, .mass, ... of the groomed jets

    jetdef = fastjet.JetDefinition(fastjet.antikt_algorithm, 0.8)
    cluster = fastjet.ClusterSequence(particles, jetdef)
    jets = cluster.constituents(min_pt=200)  # events -> jets -> constituents

    axes = contrib.OnePass_KT_Axes()
    measure = contrib.NormalizedMeasure(beta=1.0, R0=0.8)
    tau21 = contrib.NsubjettinessRatio(2, 1, axes, measure)(jets)  # events -> jets

    d2 = contrib.EnergyCorrelatorD2(beta=1.0)(jets)

    groomed = contrib.SoftDrop(beta=0.0, symmetry_cut=0.1, R0=0.8)(jets)
    groomed.mass          # the soft-drop mass
    groomed.symmetry      # z_g
    groomed.delta_R       # R_g
    groomed.constituents  # the constituents SoftDrop kept, with all their fields

    n2 = contrib.EnergyCorrelatorN2(beta=1.0)(groomed.constituents)  # groomed N2

Each result has the shape of the input, with every list of constituents replaced by
one value (or, for ``SoftDrop``, one record) per jet: here, events -> jets.

Names and arguments
-------------------

The class names match the C++ classes in ``fastjet::contrib``, and the numerical
arguments come in the same order, so the
`contrib documentation <https://fastjet.hepforge.org/contrib/>`__ applies. Options
that are enums in C++ are keyword-only strings named after the enum value:
``measure_type`` of the default N-subjettiness measures, ``measure`` and ``strategy``
of the energy correlators, and SoftDrop's ``symmetry_measure`` and
``recursion_choice``. SoftDrop's ``mu_cut``, ``mode`` and ``verbose_structure`` are
keyword-only too. For example, C++
``EnergyCorrelatorC2(1.0, EnergyCorrelator::E_theta)`` is
``EnergyCorrelatorC2(1.0, measure="E_theta")`` here.

Every object is a frozen dataclass:

* its arguments are checked when it is built: integer arguments must be integers in
  range, and string options must be one of the listed values, or a ``ValueError`` is
  raised;
* it cannot be changed after it is built; use ``dataclasses.replace`` to make a
  variant: ::

      import dataclasses

      sd = contrib.SoftDrop(beta=0.0, symmetry_cut=0.1, R0=0.8)
      sd_beta1 = dataclasses.replace(sd, beta=1.0)

* two objects with the same parameters are equal and hash the same, so they can be
  used as dictionary keys, and the ``repr`` shows every parameter;
* it can be pickled, so it can be sent to dask workers.

Inputs
------

**Momenta.** Each constituent is a record with ``px``, ``py``, ``pz`` and ``E``,
either as fields or through a behavior that computes them, such as vector's
``Momentum4D``. Constituents stored as ``pt``, ``eta``, ``phi`` and ``mass`` therefore
work once vector is registered: ::

    pf = ak.zip(
        {"pt": pf_pt, "eta": pf_eta, "phi": pf_phi, "mass": pf_mass},
        with_name="Momentum4D",
    )
    tau21 = contrib.NsubjettinessRatio(2, 1, axes, measure)(pf)

Only the four-momentum is read. Other fields of the constituents, including
list-valued ones such as indices, are ignored by the jet functions and kept by
``SoftDrop``.

**Shape.** The innermost lists of the array are the jets: each holds the
constituents of one jet. Everything around them is kept in the result:

* jets -> constituents gives one value per jet;
* events -> jets -> constituents gives events -> jets, and deeper nesting works the
  same way;
* a missing jet (``None``) gives a missing result;
* the constituent lists can sit inside records, such as an events record with a
  ``jets`` field, or jet records with a ``constituents`` field. The result keeps the
  records and replaces the constituent lists with the results, so
  ``tau2(events).jets`` holds the values for ``events.jets``;
* a flat array of constituents is a single jet, and gives a single value (or
  record).

.. note::
   Every list of momentum records is taken as one jet's constituents, so passing a
   collection of jets, such as coffea's ``events.Jet`` or the jets of a
   ``ClusterSequence``, computes over the jets as if they were constituents and
   gives one value per event. Pass the jets' constituents instead, such as
   ``events.Jet.constituents.pf``. The same applies to any other momentum collection
   in an input record, such as an ``electrons`` field next to ``jets``.

Results
-------

Jet functions
~~~~~~~~~~~~~

``Nsubjettiness``, ``NsubjettinessRatio`` and the ``EnergyCorrelator*`` classes give
one ``float64`` per jet: the value the C++ class gives for that jet. Some jets have
no well-defined value:

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Jet
     - Result
   * - no constituents
     - NaN
   * - one constituent
     - 0 for tau_N and for ECF(N) with N >= 2; NaN for ratios that divide by one of
       those, such as tau_21, C2, D2 and N2 (0/0, as in C++)

SoftDrop
~~~~~~~~

``SoftDrop`` gives one record per jet. The record is named ``Momentum4D``, so
vector's properties (``pt``, ``eta``, ``phi``, ``mass``, ...) work once vector is
registered.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Field
     - Content
   * - ``px``, ``py``, ``pz``, ``E``
     - the four-momentum of the groomed jet, the sum of its kept constituents
   * - ``delta_R``
     - R_g: the angular distance between the two branches of the splitting that
       passed the condition
   * - ``symmetry``
     - z_g: the value of the symmetry measure for that splitting
   * - ``mu``
     - the mass-drop ratio max(m1, m2) / m of that splitting
   * - ``constituents``
     - the constituents SoftDrop kept, as records of the input with all their fields

With ``verbose_structure=True`` (C++ ``set_verbose_structure()``), the record also
has ``dropped_delta_R``, ``dropped_symmetry`` and ``dropped_mu``: for each jet, a
list with the delta_R, symmetry and mu of every branch grooming dropped, in the order
they were dropped. A jet without constituents, one that fails in tagging mode, or,
as in C++, one groomed down to a single constituent gives empty lists.

When no splitting passes the condition, the result depends on ``mode``:

* ``mode="grooming"`` (the default, as in C++): the jet is groomed down to a single
  constituent, and ``delta_R``, ``symmetry`` and ``mu`` are -1, as in C++;
* ``mode="tagging"`` (C++ ``set_tagging_mode()``): the jet fails, and gives NaN in
  every number field (so a NaN mass) and no constituents.

A jet without constituents gives the same NaN result in either mode.

With ``beta=0`` the condition no longer depends on the angle, so
``SoftDrop(0.0, zcut, mu_cut=mu, mode="tagging")`` is the modified mass-drop tagger,
C++ ``ModifiedMassDropTagger(zcut, scalar_z, mu)``.

Because the kept constituents are the input records, every field survives grooming,
and the groomed jets can be passed to the other observables: ::

    groomed = contrib.SoftDrop(beta=0.0, symmetry_cut=0.1, R0=0.8)(jets)
    groomed_charge = ak.sum(groomed.constituents.charge, axis=-1)  # input has "charge"
    groomed_n2 = contrib.EnergyCorrelatorN2(beta=1.0)(groomed.constituents)

SoftDrop declusters a Cambridge/Aachen clustering of each jet's constituents, or of
its e+e- version (``ee_genkt`` with p = 0) for ``symmetry_measure="theta_E"`` and
``"cos_theta_E"``. This is the clustering SoftDrop reclusters to in C++, so the jets
can come from any jet algorithm. C++'s subtractor and reclustering options are not
available. ``R0`` defaults to 1, as in C++; set it to your jet radius.

Errors
------

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Exception
     - Raised for
   * - ``ValueError``
     - an invalid argument when building an object, such as
       ``EnergyCorrelator(2.5, 1.0)`` or ``SoftDrop(0.0, 0.1, symmetry_measure="z")``;
       a dask-awkward array with fewer than two dimensions
   * - ``TypeError``
     - an ``axes`` or ``measure`` argument that is not an axes or measure definition;
       a ``verbose_structure`` that is not ``True`` or ``False``;
       input that is not an Awkward or dask-awkward Array; an array without lists of
       constituents
   * - ``AttributeError``
     - constituents without ``px``, ``py``, ``pz`` and ``E``, as fields or through a
       behavior
   * - ``RuntimeError``
     - an error reported by FastJet itself, with FastJet's message, such as
       ``EnergyCorrelator(6, 1.0, strategy="slow")``, which C++ only implements up to
       N = 5

Dask
----

Calling an object on a ``dask_awkward.Array`` returns a lazy ``dask_awkward.Array``.
The observable runs on each partition when the result is computed: ::

    import dask_awkward as dak

    jets = dak.from_awkward(jets, npartitions=4)  # or from uproot.dask, coffea, ...
    tau21 = contrib.NsubjettinessRatio(2, 1, axes, measure)(jets)
    tau21.compute()

The input needs at least two dimensions (jets -> constituents). Column projection
works: only the columns the four-momentum comes from are loaded, plus the fields you
read later from ``SoftDrop`` constituents. ``dak.necessary_columns(tau21)`` shows
which columns those are.

On a distributed cluster the objects are pickled and sent to the workers. If the
input gets ``px``, ``py``, ``pz`` and ``E`` from vector (for example from ``pt``,
``eta``, ``phi`` and ``mass``), the workers need vector registered as well.

Threads
-------

The computation runs in C++ with the GIL released, and every call builds its own
C++ objects, so one object can be used from many threads at once, including on
free-threaded Python. The exception is ``MultiPass_Axes``: its random seeds come
from C ``rand()``, a process-wide generator, so its results change from call to
call.

Compared with the ``ClusterSequence`` methods
---------------------------------------------

``ClusterSequence`` also has ``njettiness``, ``exclusive_jets_energy_correlator``
and ``exclusive_jets_softdrop_grooming``. They give the same values as
``fastjet.contrib``, but each works only on jets from that clustering.
``fastjet.contrib`` works on any jets, returns the groomed constituents with all
their fields, and works with dask. To switch:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - ``ClusterSequence`` method
     - ``fastjet.contrib``
   * - ``cluster.exclusive_jets_softdrop_grooming(njets=n, beta=b, symmetry_cut=z, R0=r)``
     - ``contrib.SoftDrop(b, z, R0=r)(cluster.exclusive_jets_constituents(n))``
   * - ``cluster.exclusive_jets_energy_correlator(njets=n, func="d2", beta=b)``
     - ``contrib.EnergyCorrelatorD2(b)(cluster.exclusive_jets_constituents(n))``
   * - ``fastjet.ClusterSequence(jets, jetdef).njettiness(njets=[N], beta=b, R0=r)``
     - ``contrib.Nsubjettiness(N, contrib.OnePass_KT_Axes(), contrib.NormalizedMeasure(b, r))(jets)``

Things to watch for:

* ``exclusive_jets_softdrop_grooming`` defaults to ``R0=0.8``; ``SoftDrop`` defaults
  to 1, as in C++.
* The groomed-jet fields are renamed: ``deltaRsoftdrop`` is ``delta_R``,
  ``symmetrysoftdrop`` is ``symmetry``, ``Esoftdrop`` and ``pzsoftdrop`` are ``E`` and
  ``pz``, and ``ptsoftdrop``, ``etasoftdrop``, ``phisoftdrop`` and ``msoftdrop`` are
  ``pt``, ``eta``, ``phi`` and ``mass`` from vector.
* Each ``func`` of ``exclusive_jets_energy_correlator`` is a class: ``"ratio"`` is
  ``EnergyCorrelatorRatio``, ``"d2"`` is ``EnergyCorrelatorD2``, ``"generalized"`` is
  ``EnergyCorrelatorGeneralized``, ``"n2"`` is ``EnergyCorrelatorN2``, and so on.
  ``npoint`` becomes ``N`` (or ``n`` for the series). ``func="generic"`` is
  ``EnergyCorrelator(npoint, beta)`` with ``normalized=False``, and
  ``EnergyCorrelatorGeneralized(-1, npoint, beta)`` with ``normalized=True``.
* ``njettiness`` takes the measure and axes as strings and returns one column per
  value in ``njets``. With ``fastjet.contrib``, build the measure and axes objects
  and one ``Nsubjettiness`` per N.
* The values match, but the shapes can differ: ``fastjet.contrib`` keeps the jets
  dimension of its input.
