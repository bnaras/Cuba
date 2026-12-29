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

## Changes for use within R

| Date | Files | Change |
|---|---|---|
| June 2023 | `src/common/CSample.c`, `Data.c`, `Fork.c`, `Global.c`, `stddecl.h` | The global variable `cubafun_` is declared `static` in `stddecl.h`, for compilers that use `-fno-common`. |
| June 2023 | `cuba.h` | Full prototypes for the arguments of `cubainit` and `cubaexit`. |
| April and May 2025 | `src/common/Fork.c`, `Parallel.c`, `stddecl.h`, and `Integrate.c`, `Rule.c`, `Sample.c` in `src/cuhre`, `src/divonne`, `src/suave`, `src/vegas` | `sprintf` is replaced by `snprintf` or `safe_sprintf`. If `_R_INTERFACE` is defined, messages are printed with `Rprintf`, and errors call `Rf_error` and do not end the process. |
| June 2023 | `src/common/stddecl.h` | The macro `alloca` is renamed `my_alloca`. |
| April 2025 | `src/common/sock.h` | Debugging messages use R warnings. |
| April 2025 to April 2026 | `src/common/r_helpers.c`, `r_helpers.h` | New files. |
| December 2026 | `src/common/Fork.c`, `Parallel.c`, `sock.h` (deleted), `CSample.c`, `Data.c`, `Global.c`, `MSample.c`, `stddecl.h`; `cuba.h`; `makefile.in`; `decl.h`, `Integrate.c` and the main file in `src/cuhre`, `src/divonne`, `src/suave`, `src/vegas`; `Explore.c`, `Iterate.c` in `src/divonne` | The code that samples in several processes, with sockets and shared memory, is removed. The R package never compiled it. The functions `cubafork`, `cubawait`, `cubacores`, `cubaaccel`, `cubainit` and `cubaexit` are gone. The argument `spin` of the four routines is kept, but ignored. |

The lines above about `cubafun_`, `cubainit`, `cubaexit`, `Fork.c`,
`Parallel.c` and `sock.h` from 2023 and 2025 describe changes to code that was
removed in December 2026.

## Changes to the build system

| Date | Files | Change |
|---|---|---|
| June 2023 to April 2025 | `makefile.in` | Only the library with the C interface is built. |
| November 2025 | `configure.ac`, `configure`, `config.h.in`, `config.guess`, `config.sub`, `install-sh` | Support for WebAssembly, and newer versions of the GNU files. |

The R package also contains two modified copies of files from Cuba outside
this directory: `src/Cuba-win` (`config.h` and `Makefile` for Windows) and
`inst/include/cuba.h` (without the `long long int` interface).

The complete history is at <https://github.com/bnaras/Cuba>, in the branch
`R_pkg`. The branch `main` contains the original files.
