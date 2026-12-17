"""S1: recreate the binary white noise of the Gollisch lab and compute receptive fields.

The random number generator is ran1 of Numerical Recipes, as in
https://github.com/gollischlab/RecreateWhiteNoiseStimuliWithMatlab (MIT licence),
file recreateBinaryWhiteNoiseStimulus.cpp. A value below 0.5 gives -1, else +1. Within a frame the
values run over x (outer loop) and y (inner loop).
"""
import numpy as np
from numba import njit

IA, IM, IQ, IR, NTAB = 16807, 2147483647, 127773, 2836, 32
NDIV = 1 + (IM - 1) // NTAB
AM = 1.0 / IM
RNMX = 1.0 - 1.2e-7


class Ran1:
    """The state of ran1: idum, iy and the table iv. A negative seed starts a new stream."""

    def __init__(self, seed):
        self.state = np.zeros(NTAB + 2, dtype=np.int64)   # [idum, iy, iv0..iv31]
        self.state[0] = seed

    def frames(self, nx, ny, n):
        out = np.empty((n, nx, ny), dtype=np.int8)
        _fill(self.state, out.reshape(-1))
        return out


@njit(cache=True)
def _fill(st, out):
    idum = st[0]
    iy = st[1]
    for i in range(out.size):
        if idum <= 0 or iy == 0:
            if -idum < 1:
                idum = 1
            else:
                idum = -idum
            for j in range(NTAB + 7, -1, -1):
                k = idum // IQ
                idum = IA * (idum - k * IQ) - IR * k
                if idum < 0:
                    idum += IM
                if j < NTAB:
                    st[2 + j] = idum
            iy = st[2]
        k = idum // IQ
        idum = IA * (idum - k * IQ) - IR * k
        if idum < 0:
            idum += IM
        j = iy // NDIV
        iy = st[2 + j]
        st[2 + j] = idum
        temp = AM * iy
        if temp > RNMX:
            temp = RNMX
        out[i] = -1 if temp < 0.5 else 1
    st[0] = idum
    st[1] = iy
