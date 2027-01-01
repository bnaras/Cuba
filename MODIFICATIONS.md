# This is a modified version of Cuba

The original is Cuba 4.2.2 of 28 February 2022 by Thomas Hahn,
<https://feynarts.de/cuba/>.

It was modified by Balasubramanian Narasimhan for the R package `cubature`
between June 2023 and December 2026. The original author is not responsible for
these changes. Please report problems with this version at
<https://github.com/bnaras/cubature/issues>, not to the original author.

Like the original, this version is distributed under the GNU Lesser General
Public License, version 3. The license is in the file `COPYING`. All notices
in the original files have been kept.

## Changes that affect results

| Date | File | Change |
|---|---|---|
| June 2023 | `src/cuhre/common.c` | Cuhre accepts integrals in one dimension. The original requires at least two. |
| June 2023 | `src/suave/Integrate.c` | Suave uses `nnew` samples for the left region when the smallest fluctuation is not finite. |
| December 2026 | `src/divonne/Explore.c`, `Iterate.c` | Divonne stops with the code -99 when no component has a smallest and a largest value in a region, as all its values are NaN or infinite. The original went on with the region index -1 or with points that were not set, and could crash. |
| December 2026 | `src/divonne/Split.c`, `decl.h`, `Integrate.c` | The counter for the next dimension to cut starts at 0 in each call. The original kept it from one call to the next. |
| December 2026 | `src/suave/Grid.c`, `src/vegas/Grid.c` | Suave and Vegas keep their grid if the sum of the squared values is NaN, or so small or so large that its inverse is infinite or 0. The original keeps it only if the sum is 0. Otherwise its grid became NaN, and with it all later points, and Suave wrote past the end of its memory. |
| December 2026 | `src/divonne/Integrate.c` | The number of evaluations includes those at the points in `xgiven`. The original set it back to 0 after them, except in the interface to Mathematica. |
| December 2026 | `src/divonne/Integrate.c`, `Iterate.c` | In the main integration, Divonne does not divide a region further when the evaluations up to `maxeval` are needed for the other regions. The original could go on for up to 32768 regions, and then continued with a negative number of points. The number of points per region is no longer reduced, or computed with an overflow, when a region is divided. |
| December 2026 | `src/divonne/Integrate.c` | The estimate of the missing evaluations, which is the return code, is at most the largest integer. In the original it could overflow, also to a negative number. It is also positive if a region needed refinement but no evaluations were left. |
| December 2026 | `src/divonne/Integrate.c` | The return code is also positive if the final error is above the tolerance. The original does not compare them, and returns 0. The number of missing evaluations is estimated as in the plan of the original, with an error that is proportional to 1/number of points. |
| December 2026 | `src/divonne/Integrate.c` | Divonne uses the absolute tolerance that it is given, also 0. The original replaces it by 2^-104 if it is smaller, so tiny integrals converge at once. A component without an error has converged. |
| December 2026 | `src/divonne/Split.c` | The search for the position of a cut is repeated only if the last step made it better. The original also repeats it if nothing changed. If the integrand is infinite on a limit, the cut then moved to the limit, up to regions that contain only infinite values, or the search did not end. |
| December 2026 | `src/divonne/Split.c` | The search for the position of a cut ends after 100 steps. In the original, it could go back and forth between two places without end, also for smooth integrands. |
| December 2026 | `src/divonne/FindMinimum.c` | The length of a vector is also right if the squares of its elements are too large for a number, that is, from about 1e154 on. In the original, it was infinite, and the search for a minimum had a tolerance of 0 and did not end. |
| December 2026 | `src/divonne/Integrate.c` | In the partitioning phase, Divonne does not divide a region further when `maxeval` is reached. The original only looks at `maxeval` after it has divided a region several times. The first division is still complete. |
| December 2026 | `src/divonne/Sample.c` | With Sobol or random points (negative keys), the sum contains the values at all points of a region. The original leaves out the second one, but divides by the number of all points. |
| December 2026 | `src/divonne/Integrate.c` | In the main integration, each component is judged by its own error and spread. The original takes those of the first component for all components, so the results depend on their order. Cuba 1.6 of 2009 did not. |
| December 2026 | `src/suave/Integrate.c` | Suave divides the region with the largest error of the component that is farthest from its tolerance, as Cuhre does. The original always takes the first component, as it does not count them. Cuba 1.6 of 2009 did. |
| December 2026 | `src/cuhre/Integrate.c` | The state file contains the complete last block of regions, and the addresses in the file are not used. In the original, the last 8 bytes were missing, so Cuhre continued with an undefined direction for the next cut. With more than 1024 regions, it used the addresses of the earlier run. Files of the original are not used. |
| December 2026 | `src/cuhre/Integrate.c`, `decl.h` | The totals are set to the sums over all regions each time the error has fallen below a tenth of its largest value since the last sum. The original only updates them by differences. When the error had become much smaller, only rounding errors were left, and the error could be negative. |
| December 2026 | `src/cuhre/Integrate.c` | Cuhre uses the absolute tolerance that it is given, also 0. The original replaces it by 2^-104 if it is smaller, so tiny integrals converge at once. |
| December 2026 | `src/cuhre/common.c`, `Integrate.c`, `Rule.c`; `src/common/stddecl.h`, `CSample.c` | Cuhre returns -1 if it would have to store more than 2^31 coordinates and values, 17 GB. With one component, this is from 27 dimensions on. In the original, their number overflows there, and the number of points from 31 dimensions on. It allows 1024 dimensions, and stops for lack of memory or crashes. The size of the memory for the points and values, and the offsets in it, are computed as `size_t`. |
| December 2026 | `src/vegas/Integrate.c` | If the maximum number of evaluations is reached, `prob` is the same with and without a state file. The original counted one iteration too many with a state file. |
| December 2026 | `src/common/Random.c`, `stddecl.h` | The Sobol numbers are computed with 30 bits. In the original, the number of bits depends on `maxeval`. Suave, Vegas and Divonne can need more points than `maxeval`, and the original then read beyond its table, for example in Suave with `maxeval` up to 255. With 2^29 or more, it wrote beyond the row of a dimension, and with 2^30 or more, the numbers overflowed. In all other cases, the points are the same. |
| December 2026 | `Integrate.c` in `src/cuhre`, `src/divonne`, `src/suave`, `src/vegas` | The numbers of evaluations and regions are 0 when the routine refuses the number of dimensions or components. In the original they were not set. |

## Changes for use within R

| Date | Files | Change |
|---|---|---|
| June 2023 | `src/common/CSample.c`, `Data.c`, `Fork.c`, `Global.c`, `stddecl.h` | The global variable `cubafun_` is declared `static` in `stddecl.h`, for compilers that use `-fno-common`. |
| June 2023 | `cuba.h` | Full prototypes for the arguments of `cubainit` and `cubaexit`. |
| April and May 2025 | `src/common/Fork.c`, `Parallel.c`, `stddecl.h`, and `Integrate.c`, `Rule.c`, `Sample.c` in `src/cuhre`, `src/divonne`, `src/suave`, `src/vegas` | `sprintf` is replaced by `snprintf` or `safe_sprintf`. If `_R_INTERFACE` is defined, messages are printed with `Rprintf`, and errors call `Rf_error` and do not end the process. |
| June 2023 | `src/common/stddecl.h` | The macro `alloca` is renamed `my_alloca`. |
| April 2025 | `src/common/sock.h` | Debugging messages use R warnings. |
| April 2025 to December 2026 | `src/common/r_helpers.c`, `r_helpers.h` | New files. |
| December 2026 | `src/common/Fork.c`, `Parallel.c`, `sock.h` (deleted), `CSample.c`, `Data.c`, `Global.c`, `MSample.c`, `stddecl.h`; `cuba.h`; `makefile.in`; `decl.h`, `Integrate.c` and the main file in `src/cuhre`, `src/divonne`, `src/suave`, `src/vegas`; `Explore.c`, `Iterate.c` in `src/divonne` | The code that samples in several processes, with sockets and shared memory, is removed. The R package never compiled it. The functions `cubafork`, `cubawait`, `cubacores`, `cubaaccel`, `cubainit` and `cubaexit` are gone. The argument `spin` of the four routines is kept, but ignored. |
| December 2026 | `src/divonne/common.c`, `src/divonne/Integrate.c` | The integrand can also stop the integration, by returning -999, at the points in `xgiven`. In the original, this crashes, because `setjmp` is called later. |
| December 2026 | `src/cuhre/Integrate.c`, `src/suave/Integrate.c` | Pointers that change after `setjmp` and are needed after `longjmp` are `volatile`. In the original, their values are undefined then, and with the usual optimization, the memory of the regions is not freed if the integrand stops the integration. |
| December 2026 | `src/divonne/FindMinimum.c` | A negative number is multiplied by 2, not shifted to the left. C does not define such a shift, and sanitizers report it. The results are the same. |
| December 2026 | `src/common/stddecl.h`, `r_helpers.c`, `r_helpers.h` | State files also work on Windows. They are read as binary files, and a new state replaces the file of the last one. The original reads them as text, which Windows changes, and uses `rename`, which fails there if the file exists. So only the first state was saved, and it often could not be read. On other systems, nothing changes. |
| December 2026 | `src/suave/Sample.c` | The messages with the verbosity level 3 are right for all numbers of dimensions and components. The original attributes the samples of all components to the first one. Since May 2025, the message also stopped the integration in three or more dimensions. |

The lines above about `cubafun_`, `cubainit`, `cubaexit`, `Fork.c`,
`Parallel.c` and `sock.h` from 2023 and 2025 describe changes to code that was
removed in December 2026.

## Changes to the build system

| Date | Files | Change |
|---|---|---|
| June 2023 to April 2025 | `makefile.in` | Only the library with the C interface is built. |
| November 2025 | `configure.ac`, `configure`, `config.h.in`, `config.guess`, `config.sub`, `install-sh` | Support for WebAssembly, and newer versions of the GNU files. |
| December 2026 | the files of the two lines above | Deleted. The R package compiles the library with its own `src/Makevars`. The demos, the tools and the interface to Mathematica are still here, but need the original files to be built. |
| December 2026 | `src/common/Global.c` | Deleted. Its last function, `cubaverbose`, is not in `cuba.h`, and the R package did not use it. |
| December 2026 | `src/common/CSample.c`; `Cuhre.c`, `Divonne.c`, `Suave.c`, `Vegas.c` | `common.c` and `Integrate.c` are included by the main file of each routine, not by `CSample.c`, so that no routine needs its own include path. |
| December 2026 | `src/common/stddecl.h` | `bool` comes from `stdbool.h`, as the previous definition is not valid in C23. `config.h` is no longer included. |

The R package also contains a modified copy of a file from Cuba outside this
directory: `inst/include/cuba.h` (without the `long long int` interface).

The complete history is at <https://github.com/bnaras/Cuba>, in the branch
`R_pkg`. The branch `main` contains the original files.
