Python reference
================

Generated from the type stubs ``otswap/__init__.pyi`` and ``otswap/io.pyi``,
whose docstrings are the ones an IDE shows. Every function runs the code the
`C++ reference <cpp.html>`__ documents, and the `guide <guide.html>`__
explains how they work together.

otswap
------

Version
~~~~~~~

.. autoapidata:: otswap.__version__

Errors
~~~~~~

.. autoapiexception:: otswap.Error

.. autoapiexception:: otswap.ExtrapolationWarning

Configuration
~~~~~~~~~~~~~

.. autoapiclass:: otswap.Config
   :members:

.. autoapiclass:: otswap.CorrectionConfig
   :members:

.. autoapiclass:: otswap.RedshiftCut
   :members:

.. autoapiclass:: otswap.DistanceCut
   :members:

.. autoapiclass:: otswap.BoxLimits
   :members:

Distances
~~~~~~~~~

.. autoapiclass:: otswap.DistanceTable
   :members:

.. autoapifunction:: otswap.to_cartesian

.. autoapifunction:: otswap.to_sky

.. autoapifunction:: otswap.point_to_sky

Mask
~~~~

.. autoapiclass:: otswap.Mask
   :members:

Reconstruction
~~~~~~~~~~~~~~

.. autoapifunction:: otswap.reconstruct_box

.. autoapifunction:: otswap.reconstruct_lightcone

.. autoapifunction:: otswap.reconstruct_lightcone_cartesian

.. autoapifunction:: otswap.measure_mps_profile

.. autoapifunction:: otswap.measure_mps_profile_cartesian

.. autoapifunction:: otswap.reject_mask_crossings

.. autoapifunction:: otswap.recompute_means

Results
~~~~~~~

.. autoapiclass:: otswap.Result
   :members:

.. autoapiclass:: otswap.MpsProfile
   :members:

.. autoapiclass:: otswap.SelectionCounts
   :members:

Redshift-space correction
~~~~~~~~~~~~~~~~~~~~~~~~~

.. autoapifunction:: otswap.real_space_lightcone

.. autoapifunction:: otswap.real_space_box

.. autoapiclass:: otswap.RealSpaceCatalog
   :members:

.. autoapiclass:: otswap.CorrectionStatus
   :members:

.. autoapifunction:: otswap.radial_projection

.. autoapifunction:: otswap.axis_projection

.. autoapifunction:: otswap.neighbour_average

.. autoapiclass:: otswap.NeighbourAverage
   :members:

.. autoapifunction:: otswap.rsd_factor

.. autoapifunction:: otswap.rsd_factor_box

.. autoapiclass:: otswap.BiasTable
   :members:

.. autoapifunction:: otswap.shift_radially

.. autoapifunction:: otswap.shift_along_axis

Aliases
~~~~~~~

.. autoapidata:: otswap.AngleUnit

.. autoapidata:: otswap.Verbosity

OpenMP runtime
~~~~~~~~~~~~~~

.. autoapifunction:: otswap.openmp_root

otswap.io
---------

Tables
~~~~~~

.. autoapiclass:: otswap.io.Column
   :members:

.. autoapiclass:: otswap.io.Table
   :members:

.. autoapifunction:: otswap.io.read

.. autoapifunction:: otswap.io.write

.. autoapifunction:: otswap.io.read_keywords

.. autoapifunction:: otswap.io.column_names

.. autoapiclass:: otswap.io.TablePart
   :members:

.. autoapifunction:: otswap.io.write_parts

.. autoapifunction:: otswap.io.read_part

.. autoapifunction:: otswap.io.has_part

.. autoapifunction:: otswap.io.twin_file

.. autoapifunction:: otswap.io.read_bias_table

Writers
~~~~~~~

.. autoapifunction:: otswap.io.write_displacement_mean

.. autoapidata:: otswap.io.DisplacementGroup

.. autoapifunction:: otswap.io.read_displacement_mean

.. autoapifunction:: otswap.io.write_displacement_complete

.. autoapifunction:: otswap.io.read_displacement_complete

.. autoapifunction:: otswap.io.write_real_space_catalog

.. autoapidata:: otswap.io.CatalogGroup

.. autoapifunction:: otswap.io.write_mps_profile
