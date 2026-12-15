# Benchmark comparisons

[Download the benchmark dataset (ZIP)](https://brandynlucca.github.io/SpheroidalWaves.jl/benchmark-data.zip), extract the archive into `benchmark/` and run either command from the repository root.

```sh
julia --project=. benchmark/compare_wolfram.jl
julia --project=. -O1 benchmark/compare_literature.jl
```

## Comparisons by source

The 18,562 comparisons include 4,542 Wolfram|Alpha results, 13,428 published values and 592 Wronskians derived from published radial functions and derivatives.

### Angular functions

| Source | First kind | First-kind derivative | Second kind | Second-kind derivative | Notes |
| --- | ---: | ---: | ---: | ---: | --- |
| [Wolfram\|Alpha][wolfram] | 792 | 677 | 337 | 328 | Prolate and oblate |
| [Hunter et al. (1965), Vol. II][hunter_2] | 378 | 378 | 0 | 0 | Bandwidths 0.1, 5, 10 |
| [Abramowitz and Stegun (1967)][abramowitz_stegun] | 945 | 0 | 0 | 0 | NBS 55, sixth printing |
| [Rhodes (1970)][rhodes] | 7 | 7 | 0 | 0 | Zero Gegenbauer parameter |
| [Miles (1975)][miles] | 35 | 0 | 0 | 0 | NRL and “Exact” columns |
| [Van Buren et al. (1975), Vol. I][van_buren_1] | 70 | 0 | 0 | 0 | Prolate, degrees 0–9 |
| [Van Buren et al. (1975), Vol. II][van_buren_2] | 70 | 0 | 0 | 0 | Oblate, degrees 0–9 |
| [Beu and Câmpeanu (1983a)][beu_angular] | 450 | 0 | 0 | 0 | PASWFN output |
| [Zhang and Jin (1996)][zhang_jin] | 528 | 516 | 0 | 0 | Finite entries only |
| [Li et al. (1998)][li] | 6 | 0 | 0 | 0 | Computed columns |
| [Falloon et al. (2003)][falloon] | 4 | 4 | 4 | 4 | Integer degrees and orders |
| [Kirby (2006)][kirby] | 2 | 0 | 0 | 0 | `swf-fm` results |
| [Karoui and Moumni (2008)][karoui_moumni] | 23 | 0 | 0 | 0 | Unit angular norm |
| **Total** | **3,310** | **1,582** | **341** | **332** | |

### Radial functions

| Source | First kind | First-kind derivative | Second kind | Second-kind derivative | Tabulated Wronskian | Derived Wronskian | Notes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| [Wolfram\|Alpha][wolfram] | 481 | 459 | 360 | 390 | 0 | 0 | Prolate and oblate |
| [Flammer (1957)][flammer] | 320 | 0 | 0 | 0 | 0 | 0 | Selected panels |
| [Hunter et al. (1965), Vol. I][hunter_1] | 60 | 60 | 60 | 60 | 0 | 60 | Bandwidths 0.1, 5, 10 |
| [Abramowitz and Stegun (1967)][abramowitz_stegun] | 278 | 0 | 278 | 0 | 0 | 0 | NBS 55, sixth printing |
| [Miles (1975)][miles] | 188 | 0 | 174 | 0 | 0 | 0 | NRL and “Exact” columns |
| [Beu and Câmpeanu (1983b)][beu_radial] | 200 | 0 | 200 | 0 | 0 | 0 | Five partial entries |
| [Zhang and Jin (1996)][zhang_jin] | 528 | 528 | 528 | 528 | 0 | 528 | Finite entries only |
| [Li et al. (1998)][li] | 4 | 0 | 4 | 4 | 4 | 0 | [Erratum][li_erratum] |
| [Falloon et al. (2003)][falloon] | 4 | 4 | 4 | 4 | 0 | 4 | Integer degrees and orders |
| [Kirby (2006)][kirby] | 1 | 0 | 0 | 0 | 0 | 0 | `swf-fm` results |
| **Total** | **2,064** | **1,051** | **1,608** | **986** | **4** | **592** | |

### Eigenvalues and Fourier products

| Source | Eigenvalue | Concentration eigenvalue | Fourier eigenvalue magnitude | Fourier eigenvalue × angular function | Notes |
| --- | ---: | ---: | ---: | ---: | --- |
| [Wolfram\|Alpha][wolfram] | 718 | 0 | 0 | 0 | Prolate and oblate |
| [Stratton et al. (1956)][stratton] | 80 | 0 | 0 | 0 | Four modes per geometry |
| [Slepian and Pollak (1961)][slepian_pollak] | 0 | 45 | 0 | 0 | Order zero |
| [Hunter et al. (1965), Vol. I][hunter_1] | 57 | 0 | 0 | 0 | Bandwidths 0.1, 5, 10 |
| [Slepian and Sonnenblick (1965)][slepian_sonnenblick] | 600 | 538 | 0 | 0 | Nonzero concentrations |
| [Abramowitz and Stegun (1967)][abramowitz_stegun] | 1,260 | 0 | 0 | 0 | NBS 55, sixth printing |
| [Rhodes (1970)][rhodes] | 14 | 14 | 14 | 0 | Zero Gegenbauer parameter |
| [Lytle and Deadrick (1973)][lytle] | 160 | 0 | 0 | 0 | Real and complex parameters |
| [Miles (1975)][miles] | 60 | 0 | 0 | 0 | NRL and “Exact” columns |
| [Zhang and Jin (1996)][zhang_jin] | 1,344 | 0 | 0 | 0 | Finite entries only |
| [Li et al. (1998)][li] | 16 | 0 | 0 | 0 | Computed columns |
| [Falloon et al. (2003)][falloon] | 18 | 0 | 0 | 0 | Integer degrees and orders |
| [Kirby (2006)][kirby] | 3 | 0 | 0 | 0 | `swf-fm` results |
| [Karoui and Moumni (2008)][karoui_moumni] | 0 | 85 | 0 | 0 | Unit angular norm |
| [Osipov and Rokhlin (2014)][osipov_rokhlin] | 0 | 0 | 20 | 26 | 94 skipped by benchmark |
| **Total** | **4,330** | **682** | **34** | **26** | |

### Coefficients, norms and factors

| Source | Expansion coefficient | Angular norm | Joining factor | Radial normalization factor | Notes |
| --- | ---: | ---: | ---: | ---: | --- |
| [Stratton et al. (1956)][stratton] | 1,260 | 0 | 0 | 0 | Four modes per geometry |
| [Flammer (1957)][flammer] | 152 | 100 | 0 | 0 | Selected panels |
| [Hunter et al. (1965), Vol. I][hunter_1] | 0 | 57 | 0 | 0 | Bandwidths 0.1, 5, 10 |
| [Abramowitz and Stegun (1967)][abramowitz_stegun] | 0 | 0 | 35 | 0 | NBS 55, sixth printing |
| [Falloon et al. (2003)][falloon] | 0 | 0 | 8 | 8 | Integer degrees and orders |
| **Total** | **1,412** | **157** | **43** | **8** | |

## Sources

Wolfram references include the [eigenvalue](https://reference.wolfram.com/language/ref/SpheroidalEigenvalue.html), angular functions ([PS](https://reference.wolfram.com/language/ref/SpheroidalPS.html), [PSPrime](https://reference.wolfram.com/language/ref/SpheroidalPSPrime.html), [QS](https://reference.wolfram.com/language/ref/SpheroidalQS.html), [QSPrime](https://reference.wolfram.com/language/ref/SpheroidalQSPrime.html)) and radial functions ([S1](https://reference.wolfram.com/language/ref/SpheroidalS1.html), [S1Prime](https://reference.wolfram.com/language/ref/SpheroidalS1Prime.html), [S2](https://reference.wolfram.com/language/ref/SpheroidalS2.html), [S2Prime](https://reference.wolfram.com/language/ref/SpheroidalS2Prime.html)).

[wolfram]: https://www.wolframalpha.com/
[stratton]: https://archive.org/details/spheroidalwavefu0000stra
[flammer]: https://books.google.com/books?id=n6UNAQAAIAAJ
[slepian_pollak]: https://doi.org/10.1002/j.1538-7305.1961.tb03976.x
[hunter_1]: https://hdl.handle.net/2027.42/5662
[hunter_2]: https://hdl.handle.net/2027.42/5663
[slepian_sonnenblick]: https://doi.org/10.1002/j.1538-7305.1965.tb04200.x
[abramowitz_stegun]: https://digital.library.unt.edu/ark:/67531/metadc40301/m2/1/high_res_d/applmathser55_w.pdf
[rhodes]: https://nvlpubs.nist.gov/nistpubs/jres/74B/jresv74Bn3p187_A1b.pdf
[lytle]: https://summa.unm.edu/notes/Mathematics/0032.pdf
[miles]: https://doi.org/10.1002/sapm1975544315
[van_buren_1]: https://books.google.com/books?id=CFLqDuuBD-YC&pg=PA1
[van_buren_2]: https://books.google.com/books?id=bLPvAAAAMAAJ&pg=PA1
[beu_angular]: https://doi.org/10.1016/0010-4655(83)90061-9
[beu_radial]: https://doi.org/10.1016/0010-4655(83)90060-7
[zhang_jin]: https://math.nist.gov/opsf/books/zhang.html
[li]: https://doi.org/10.1103/PhysRevE.58.6792
[li_erratum]: https://doi.org/10.1103/PhysRevE.71.069901
[falloon]: https://doi.org/10.1088/0305-4470/36/20/309
[kirby]: https://doi.org/10.1016/j.cpc.2006.06.006
[karoui_moumni]: https://doi.org/10.1016/j.acha.2007.06.004
[osipov_rokhlin]: https://doi.org/10.1016/j.acha.2013.04.002
