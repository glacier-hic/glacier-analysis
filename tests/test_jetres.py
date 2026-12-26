"""analysis/jetcorr/jetres.py: the smearing's width, order and reproducibility."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "analysis"))
from jetcorr.jetres import CMS, JER, sigma, smear  # noqa: E402
from jetcorr.keys import event_key  # noqa: E402


def jets(pt):
    j = np.zeros((len(pt), 9))
    j[:, 1], j[:, 2], j[:, 6] = pt, np.arange(len(pt)), np.array(pt) / 10
    return j


def test_resolution_of_the_paper():
    # arXiv:1711.09738's text: 18 % (14 %) at 30 (60) GeV in p+p, 35 % (22 %) smeared to Pb+Pb 0-30 %; for the
    # latter its own table gives 33 % (20.5 %), lower by the 7 % it quotes as the parameters' uncertainty
    np.testing.assert_allclose(sigma(np.array([30., 60.]), CMS["pp"]), (.18, .14), atol=.006)
    np.testing.assert_allclose(sigma(np.array([30., 60.]), CMS["PbPb_0_30_full"]), (.35, .22), rtol=.075)
    assert CMS["PbPb"].N == 0 and CMS["PbPb"][:2] == CMS["PbPb_0_30_full"][:2]


def test_width_mean_and_independence():
    f = []
    for e in range(400):
        for k in range(10):
            s = smear(jets([130., 100.]), JER(.06, .95), event_key(1, "file", e), k)
            f.append(s[np.argsort(s[:, 2]), 1] / (130, 100))
    f = np.array(f)
    want = sigma(np.array([130., 100.]), JER(.06, .95))
    np.testing.assert_allclose(f.mean(0), 1, atol=4 * want.max() / len(f) ** .5)
    np.testing.assert_allclose(f.std(0), want, rtol=.05)
    assert abs(np.corrcoef(f.T)[0, 1]) < .06 and abs(np.corrcoef(f[:-1, 0], f[1:, 0])[0, 1]) < .06


def test_sorted_reproducible_and_otherwise_unchanged():
    j, swapped = jets([101., 100., 40.]), 0
    for e in range(50):
        key = event_key(1, "file", e)
        a = smear(j, CMS["PbPb"], key, 3)
        assert np.array_equal(a, smear(j, CMS["PbPb"], key, 3)) and (np.diff(a[:, 1]) <= 0).all()
        assert not np.array_equal(a, smear(j, CMS["PbPb"], key, 4))
        np.testing.assert_allclose(a[:, 6], a[:, 1] / 10)
        assert sorted(a[:, 2]) == [0, 1, 2]
        swapped += a[0, 2] == 1
    assert 10 < swapped < 40 and np.array_equal(j, jets([101., 100., 40.]))
    assert np.array_equal(smear(j, JER(0, 0), 5), j) and len(smear(jets([]), CMS["pp"], 5)) == 0
