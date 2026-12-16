#!/bin/sh
# Define your module path here
MODULEPATH="$(dirname "$(dirname "$(pwd)")")"
echo $MODULEPATH
DUMUXPATH="${MODULEPATH}/build-cmake/appl"
EXECUTABLE="pseudo3D_stokes"
export PYTHONPATH=$PYTHONPATH:${MODULEPATH}/preprocessing/localdrag/

# runs the in-solver height-averaged drag mode: the drag prefactors are
# computed from the height maps inside the C++ solver, no lambda files
# and no localdrag preprocessing needed
python3 runStokesGeneric.py -dir test_singlePrecipitate_heightAveraged -vs 1e-6 -height 36.0e-6 -dumux $DUMUXPATH -exec $EXECUTABLE -get_phi -vtu -govEq brinkman -no_lambda -heightAveraged
