Plugin Algorithms
=================

Besides its native algorithms (anti-kt, kt, Cambridge/Aachen, ...), FastJet provides
others as *plugins*. To use one, build the plugin with its parameters and pass it to
``JetDefinition``. The definition then works like any other, with Awkward Arrays,
dask-awkward arrays and the classic interface: ::

    import fastjet

    jetdef = fastjet.JetDefinition(fastjet.SISConePlugin(0.7, 0.75))
    cluster = fastjet.ClusterSequence(particles, jetdef)
    jets = cluster.inclusive_jets(min_pt=20)

The class names and the order of the arguments are those of the C++ plugins. Options
that are enums in C++ are strings named after the enum value, such as
``split_merge_scale="SM_pttilde"``.

``JetDefinition`` takes no other arguments with a plugin. To combine particles in
another way than the E scheme, call ``set_recombination_scheme`` on the definition. Some
cone plugins always use their own recombination.

The Fortran plugin PxCone is not available.

e+e- collisions
---------------

JADE and Valencia are sequential algorithms, so their jets can be had for a given
resolution or number of jets: ::

    jade = fastjet.JetDefinition(fastjet.JadePlugin())
    cluster = fastjet.ClusterSequence(particles, jade)
    jets = cluster.exclusive_jets_ycut(0.01)  # stop once every y_ij is above 0.01
    y23 = cluster.exclusive_ymerge(2)  # where three jets become two

The e+e- Cambridge algorithm takes its resolution when it is built, and its jets are the
inclusive ones: ::

    cambridge = fastjet.JetDefinition(fastjet.EECambridgePlugin(ycut=0.01))
    jets = fastjet.ClusterSequence(particles, cambridge).inclusive_jets()

.. currentmodule:: fastjet

.. autoclass:: JadePlugin
.. autoclass:: EECambridgePlugin
.. autoclass:: SISConeSphericalPlugin

Valencia comes from fastjet-contrib, so it is in ``fastjet.contrib``, as in C++.

.. autoclass:: fastjet.contrib.ValenciaPlugin

Hadron collisions
-----------------

Of these cone algorithms only SISCone is infrared and collinear safe. The others
reproduce what past experiments used.

.. autoclass:: SISConePlugin
.. autoclass:: CDFMidPointPlugin
.. autoclass:: CDFJetCluPlugin
.. autoclass:: D0RunIConePlugin
.. autoclass:: D0RunIpre96ConePlugin
.. autoclass:: D0RunIIConePlugin
.. autoclass:: ATLASConePlugin
.. autoclass:: CMSIterativeConePlugin
.. autoclass:: TrackJetPlugin

Combining definitions
---------------------

.. autoclass:: NestedDefsPlugin
.. autoclass:: GridJetPlugin
