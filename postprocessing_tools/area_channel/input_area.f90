0              ! begin, first step (if larger than nstart in sc_compiled/input.f90)
100000000      ! finish, last step (if lower than nend in sc_compiled/input.f90, -1 to ignore)
1000           ! step between fields (if larger than the dump frequency of the run)
0.05           ! band: area from points with |phi| < 1-2*band only (rescaled by 1/(2*(1-2*band)))
