import random

import pytest

IUPAC_DNA = "ACGTRYSWKMBDHVN"


@pytest.fixture
def rng():
    return random.Random(12345)


def random_seqs(rng, n, alphabet="ACGT", lo=0, hi=60, lower_frac=0.0):
    out = []
    for _ in range(n):
        s = "".join(rng.choice(alphabet) for _ in range(rng.randint(lo, hi)))
        if lower_frac and rng.random() < lower_frac:
            s = s.lower()
        out.append(s)
    return out
