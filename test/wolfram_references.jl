# Prolate angular values, coordinate derivatives and radial values from Wolfram|Alpha
# (https://www.wolframalpha.com/) and separately supplied Wolfram results.
# https://reference.wolfram.com/language/guide/SpheroidalAndRelatedFunctions.html
# https://reference.wolfram.com/language/ref/SpheroidalPS.html
# https://reference.wolfram.com/language/ref/SpheroidalPSPrime.html
# https://reference.wolfram.com/language/ref/SpheroidalS1.html
# https://reference.wolfram.com/language/ref/SpheroidalS2.html
# Commands are reconstructed from exact inputs except for the marked original.
(
    # Wolfram|Alpha
    angular = (
        # N[SpheroidalPS[0,0,0,3/10],30]
        # N[SpheroidalPSPrime[0,0,0,3/10],30]
        (0, 0, 0, 3//10, 1.0, 0.0),
        # N[SpheroidalPS[1,0,0,3/10],30]
        # N[SpheroidalPSPrime[1,0,0,3/10],30]
        (0, 1, 0, 3//10, 0.3, 1.0),
        # N[SpheroidalPS[2,1,1/2,1/4],30]
        # N[SpheroidalPSPrime[2,1,1/2,1/4],30]
        (1, 2, 1//2, 1//4, -0.7309295344004918, -2.7222906159495754),
        # N[SpheroidalPS[3,2,1,1/2],30]
        # N[SpheroidalPSPrime[3,2,1,1/2],30]
        (2, 3, 1, 1//2, 5.65036805385163, 3.4543263211124438),
        # N[SpheroidalPS[5,2,10,3/5],30]
        # N[SpheroidalPSPrime[5,2,10,3/5],30]
        (2, 5, 10, 3//5, 13.831303334796436, 21.40430253808833)
    ),
    # Wolfram|Alpha
    radial = (
        # N[SpheroidalS1[0,0,1/2,3/2],30]
        (1, 0, 0, 1//2, 3//2, 0.9355129525869241),
        # N[SpheroidalS1[1,0,1,2],120]
        (1, 0, 1, 1, 2, big"0.45603690333332372100494242600202824193682868459324"),
        # N[SpheroidalS1[3,2,2,9/5],30]
        (1, 2, 3, 2, 9//5, 0.1681696391119482),
        # N[SpheroidalS2[2,1,1/2,13/10],30]
        (2, 1, 2, 1//2, 13//10, -24.89681123745018)
    ),
    # Original Wolfram input SpheroidalPS[1,1,0.3,0]
    # N[SpheroidalPSPrime[1,1,3/10,0],30] checks the zero slope from parity.
    origin = (1, 1, 3//10, 0, -1.001795214382128, 0.0),
    # Wolfram
    angular_quad = (
        # N[SpheroidalPS[1,1,5,1-10^-20],120]
        (1, 1, 5, 1 - 1//big(10)^20,
            big"-2.301112706215036020011242122509447123295245283917268939039451127926383217315674733290126393090031802081648396300088965e-11"),
        # N[SpheroidalPS[2,0,5,0],120]
        (0, 2, 5, 0, big"-0.427292880720811382968058194313112037521173128267084567891239976")
    ),
    # Wolfram
    small_radial = (
        # N[SpheroidalS1[1,0,1/10,2],30]
        (1, 0, 1, 1//10, 2, 0.06642698122211762),
        # N[SpheroidalS2[1,0,1/100,2],120]
        (2, 0, 1, 1//100, 2, big"-2958.897611846449350102731791001293876590218151081837314"),
        # N[SpheroidalS2[1,0,1/1000,2],120]
        (2, 0, 1, 1//1000, 2, big"-295837.3950030077336871204221250744159129119120049634542")
    )
)
