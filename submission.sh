#!/bin/sh
git clone ${https://gitlab-sim.informatik.uni-stuttgart.de/bahiwaor/implementation} ${bahiwaor}
cd ${bahiwaor} || exit
git checkout ${2851e441f0b51dd085ebd91ee30198a3798cf80a}
