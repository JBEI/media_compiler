"""
Design of Experiments (DOE) code supporting ART.

Created by Mark Forrer.

Code in this module is a small subset of simplified / updated code from [PyDOE3][1]. This code was
derived from their commit [b1b134d][2], the latest of `PyDOE3/doe_lhs.py`as of 8/25/25.

[1]: https://github.com/relf/pyDOE3/tree/master
[2]: https://github.com/relf/pyDOE3/blob/b1b134db79093912e97554c6995d49d8466e1576/pyDOE3/doe_lhs.py
--------

**From `PyDOE3/doe_lhs.py`**:

This code was originally published by the following individuals for use with
Scilab:
    Copyright (C) 2012 - 2013 - Michael Baudin
    Copyright (C) 2012 - Maria Christopoulou
    Copyright (C) 2010 - 2011 - INRIA - Michael Baudin
    Copyright (C) 2009 - Yann Collette
    Copyright (C) 2009 - CEA - Jean-Marc Martinez

    website: forge.scilab.org/index.php/p/scidoe/sourcetree/master/macros

Much thanks goes to these individuals. It has been converted to Python by Abraham Lee.

-----------
**From the PyDOE LICENSE**:

Copyright (c) 2014, Abraham D. Lee
Copyright (c) 2018, Rickard Sjögren & Daniel Svensson
Copyright (c) 2023, Rémi Lafage
All rights reserved.

Redistribution and use in source and binary forms, with or without modification,
are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice,
this list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
this list of conditions and the following disclaimer in the documentation
and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its contributors
may be used to endorse or promote products derived from this software without
specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO,
THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY,
OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
THE POSSIBILITY OF SUCH DAMAGE.


"""

import numpy as np
from numpy.typing import NDArray
from scipy import spatial


def _lhsclassic(n: int, samples: int, randomstate: np.random.RandomState):
    # Generate the intervals
    cut = np.linspace(0, 1, samples + 1)

    # Fill points uniformly in each interval
    u = randomstate.rand(samples, n)
    a = cut[:samples]
    b = cut[1 : samples + 1]
    rdpoints = np.zeros_like(u)
    for j in range(n):
        rdpoints[:, j] = u[:, j] * (b - a) + a

    # Make the random pairings
    H = np.zeros_like(rdpoints)
    for j in range(n):
        order = randomstate.permutation(range(samples))
        H[:, j] = rdpoints[order, j]

    return H


def lhs_maximin(
    n: int,
    samples: int,
    iterations: int = 5,
    random_state: np.random.RandomState | int | None = None,
) -> NDArray:
    """
    Generate a latin-hypercube design using the "maximin" criterion, where the minimum distance
    between all samples has been maximized.

    :param n: The number of factors to generate samples for
    :param samples : The number of samples to generate for each factor
    :param iterations: The number of times to run LHS classic to generate sample candidates
    :param randomstate : Random state (or seed-number) which controls the seed and random draws

    :returns: 2d-array
        An n-by-samples design matrix that has been normalized so factor values are uniformly
        spaced between zero and one.

    Example
    -------

    A 3-factor design with 4 samples where the minimum distance between
    all samples has been maximized::

        >>> lhs_maximin(3, samples=4, random_state=42)
        array([[0.69754389, 0.2997106 , 0.96250964],
               [0.10585037, 0.09872038, 0.73157522],
               [0.25351996, 0.65148999, 0.07337204],
               [0.91276926, 0.97873992, 0.42783549]])

    """
    if random_state is None:
        random_state = np.random.RandomState()
    elif not isinstance(random_state, np.random.RandomState):
        random_state = np.random.RandomState(random_state)

    maxdist = 0
    H = None

    # Maximize the minimum distance between points
    for _ in range(iterations):
        Hcandidate = _lhsclassic(n, samples, random_state)

        d = spatial.distance.pdist(Hcandidate, "euclidean")
        if maxdist < np.min(d):
            maxdist = np.min(d)
            H = Hcandidate.copy()

    return H
