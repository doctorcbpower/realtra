# Arepo compile-time options for the gravity-only live-disc test (templates/arepo_param_collisionless.txt.in).
#   cp hpc/cases/live_disc/Config.sh /path/to/a/copy/of/arepo/Config.sh && cd /path/to/a/copy/of/arepo && make -j
SELFGRAVITY
HIERARCHICAL_GRAVITY
CELL_CENTER_GRAVITY
GRAVITY_NOT_PERIODIC
ALLOW_DIRECT_SUMMATION
DIRECT_SUMMATION_THRESHOLD=500
NSOFTTYPES=3                        # gas, halo, stars
MULTIPLE_NODE_SOFTENING
TREE_BASED_TIMESTEPS
DOUBLEPRECISION=1
NGB_TREE_DOUBLEPRECISION
PROCESS_TIMES_OF_OUTPUTLIST
HAVE_HDF5
