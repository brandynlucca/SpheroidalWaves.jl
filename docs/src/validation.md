# Validation

The benchmark compares `SpheroidalWaves.jl` results with published tables and Wolfram|Alpha values for prolate and oblate geometries. The reference data span a range of orders $m$, degrees $n$ and real or complex parameters $c$.

[Download the benchmark dataset (ZIP)](https://brandynlucca.github.io/SpheroidalWaves.jl/benchmark-data.zip)

## Reference sources

Primes denote derivatives with respect to the angular coordinate $\eta$ or the radial coordinate $x$.

| Source | Reference quantities |
|:-------|:--------------------|
| [Wolfram\|Alpha](https://www.wolframalpha.com/) | $\lambda_{mn}$, $S_{mn}$, $S_{mn}'$, $Q$, $Q'$, $R_{mn}^{(1)}$, $R_{mn}^{(1)\prime}$, $R_{mn}^{(2)}$, $R_{mn}^{(2)\prime}$ |
| [Stratton et al. (1956)](https://archive.org/details/spheroidalwavefu0000stra) | $\lambda_{mn}$, $d_l$ |
| [Flammer (1957)](https://books.google.com/books?id=n6UNAQAAIAAJ) | $d_l$, $\lVert S_{mn}\rVert_2^2$, $R_{mn}^{(1)}$ |
| [Slepian and Pollak (1961)](https://doi.org/10.1002/j.1538-7305.1961.tb03976.x) | $\Lambda_n$ |
| [Hunter et al. (1965), Vol. I](https://hdl.handle.net/2027.42/5662) | $\lambda_{mn}$, $\lVert S_{mn}\rVert_2^2$, $R_{mn}^{(1)}$, $R_{mn}^{(1)\prime}$, $R_{mn}^{(2)}$, $R_{mn}^{(2)\prime}$, $W$ |
| [Hunter et al. (1965), Vol. II](https://hdl.handle.net/2027.42/5663) | $S_{mn}$, $S_{mn}'$ |
| [Slepian and Sonnenblick (1965)](https://doi.org/10.1002/j.1538-7305.1965.tb04200.x) | $\lambda_{mn}$, $\Lambda_n$ |
| [Abramowitz and Stegun (1967)](https://digital.library.unt.edu/ark:/67531/metadc40301/m2/1/high_res_d/applmathser55_w.pdf) | $\lambda_{mn}$, $S_{mn}$, $R_{mn}^{(1)}$, $R_{mn}^{(2)}$, $K_n^m$ |
| [Rhodes (1970)](https://nvlpubs.nist.gov/nistpubs/jres/74B/jresv74Bn3p187_A1b.pdf) | $\lambda_{mn}$, $S_{mn}$, $S_{mn}'$, $\Lambda_n$, $\lvert\mu_n\rvert$ |
| [Lytle and Deadrick (1973)](https://summa.unm.edu/notes/Mathematics/0032.pdf) | $\lambda_{mn}$ |
| [Miles (1975)](https://doi.org/10.1002/sapm1975544315) | $\lambda_{mn}$, $S_{mn}$, $R_{mn}^{(1)}$, $R_{mn}^{(2)}$ |
| [Van Buren et al. (1975), Vol. I](https://books.google.com/books?id=CFLqDuuBD-YC&pg=PA1) | $S_{mn}$ |
| [Van Buren et al. (1975), Vol. II](https://books.google.com/books?id=bLPvAAAAMAAJ&pg=PA1) | $S_{mn}$ |
| [Beu and Câmpeanu (1983a)](https://doi.org/10.1016/0010-4655(83)90061-9) | $S_{mn}$ |
| [Beu and Câmpeanu (1983b)](https://doi.org/10.1016/0010-4655(83)90060-7) | $R_{mn}^{(1)}$, $R_{mn}^{(2)}$ |
| [Zhang and Jin (1996)](https://math.nist.gov/opsf/books/zhang.html) | $\lambda_{mn}$, $S_{mn}$, $S_{mn}'$, $R_{mn}^{(1)}$, $R_{mn}^{(1)\prime}$, $R_{mn}^{(2)}$, $R_{mn}^{(2)\prime}$, $W$ |
| [Li et al. (1998)](https://doi.org/10.1103/PhysRevE.58.6792) | $\lambda_{mn}$, $S_{mn}$, $R_{mn}^{(1)}$, $R_{mn}^{(2)}$, $R_{mn}^{(2)\prime}$, $W$ |
| [Falloon et al. (2003)](https://doi.org/10.1088/0305-4470/36/20/309) | $\lambda_{mn}$, $S_{mn}$, $S_{mn}'$, $Q$, $Q'$, $R_{mn}^{(1)}$, $R_{mn}^{(1)\prime}$, $R_{mn}^{(2)}$, $R_{mn}^{(2)\prime}$, $K_n^m$, $A_n^m$, $W$ |
| [Kirby (2006)](https://doi.org/10.1016/j.cpc.2006.06.006) | $\lambda_{mn}$, $S_{mn}$, $R_{mn}^{(1)}$ |
| [Karoui and Moumni (2008)](https://doi.org/10.1016/j.acha.2007.06.004) | $\Lambda_n$, $S_{mn}$ |
| [Osipov and Rokhlin (2014)](https://doi.org/10.1016/j.acha.2013.04.002) | $\lvert\mu_n\rvert$, $\mu_n S_n$ |

!!! note "Angular sign convention"
    For the prolate mode $m=0$, $n=1$, `Wolfram|Alpha` can reverse the signs of $S_{01}$, $S_{01}'$, $Q$ and $Q'$ together as $c$ increases. `SpheroidalWaves.jl` follows the [DLMF sign convention](https://dlmf.nist.gov/30.4#E1), $S_{01}'(c,0)>0$.
