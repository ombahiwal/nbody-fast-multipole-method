#!/bin/sh
git clone https://gitlab-sim.informatik.uni-stuttgart.de/bahiwaor/implementation.git bahiwaor
cd bahiwaor || exit
git checkout ${COMMIT_HASH}
