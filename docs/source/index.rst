Welcome to LEC's documentation!
-------------------------------

LEC (Laser Electron Collision) is a particle code for the collision of a relativistic electron, or an electron bunch, with an intense laser pulse. The electrons move under the Lorentz force in an analytic laser field, with classical, QED-assisted or stochastic (QED) radiation reaction. LEC computes the electron trajectories and energies, the emitted photon spectrum and, optionally, Bethe-Heitler pair production in a converter target. It is written in Fortran 90 and parallelised with MPI and OpenMP; the analysis and plotting tools are Python scripts.

This documentation is for users who know the Unix command line. Users fluent in Fortran 90 and Python can jump to the sections they need:

- :doc:`begin`: what LEC does, how to build and run it.
- :doc:`running`: the input file ``input.dat`` and every parameter.
- :doc:`outputs`: the files a run writes and the Python tools that read and plot them.
- :doc:`examples`: the example decks shipped in ``examples/`` and their results.
- :doc:`models`: units, laser fields, electron beam and the radiation-reaction and QED models.
- :doc:`developers`: code structure, parallelisation, regression tests and credits.

.. warning::

   This code is still in active development. Input and output may change from time to time.

************
Installation
************
.. toctree::
   :caption: INSTALLATION
   :maxdepth: 2
   :hidden:

   begin

*****
Usage
*****
.. toctree::
   :caption: USAGE
   :maxdepth: 2
   :hidden:

   running
   outputs
   examples

******
Models
******
.. toctree::
   :caption: MODELS
   :maxdepth: 2
   :hidden:

   models

***********
Developers
***********
.. toctree::
   :caption: DEVELOPERS
   :maxdepth: 2
   :hidden:

   developers
