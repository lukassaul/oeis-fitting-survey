from oeis_fp.smoke import preprocess, classify, design

def test_depth():
    assert preprocess([0,1,2])[0] == 0
    assert preprocess([1,2,3])[0] == 1
    assert preprocess([3,4,5])[0] == 2

def test_uncapped_depth():
    import math
    import numpy as np
    for value, expected in ((16, 3), (65536, 3), (2**1000, 4),
                            (2**(2**24), 5)):
        depth, reason, blockers, y = preprocess([value, value * 2])
        assert depth == expected
        assert reason == "transformed_not_above_one"
        assert blockers == [0, 1]
        expected_y = np.array([math.log(value), math.log(value * 2)])
        for _ in range(expected - 1):
            expected_y = np.log(expected_y)
        np.testing.assert_array_equal(y, expected_y)

def test_log_blockers():
    import numpy as np
    depth, reason, blockers, y = preprocess([16, 2**1000, 3])
    assert (depth, reason, blockers) == (2, "transformed_not_above_one", [2])
    assert len(y) == 3
    assert preprocess([-1, 0, 16])[:3] == (0, "nonpositive_original", [0, 1])
    # Exact integer boundary around ln(x) = 1; zero after ln(1) is retained.
    assert preprocess([1])[:3] == (1, "transformed_not_above_one", [0])
    assert preprocess([2])[:3] == (1, "transformed_not_above_one", [0])
    assert preprocess([3])[:3] == (2, "transformed_not_above_one", [0])
    _, _, _, y = preprocess([1, 16])
    np.testing.assert_array_equal(y, [0, np.log(16)])


def test_period():
    assert classify([1,2]*4)["exact_period"] == 2
    assert classify([1,2,3]*2+[1,2])["exact_period"] is None

def test_design():
    for n in (8,32,64,128):
        for f in ("chebyshev","real_fourier","dct2","walsh","haar","hermite"):
            assert design(n,f,2).shape == (n,2)
        assert design(n,"cubic_spline",2) is None


def test_preprocessing_profile():
    import math
    from oeis_fp.smoke import preprocessing_profile
    for raw in ([0, 0], [-3, 5], [1, 16], [16, 65536]):
        d, reason, blockers, y = preprocess(raw)
        p = preprocessing_profile(raw, list(map(str, raw)), y, d, reason, blockers, 7)
        assert p["compression"]["log_depth"] == d
        assert p["compression"]["blocking_indices"] == [7+i for i in blockers]
        assert p["raw_scale"]["minimum"] == str(min(raw))
        assert p["raw_scale"]["maximum"] == str(max(raw))
        assert p["amplitude_scaling"] == {"operation": "identity", "offset": 0, "multiplier": 1}
        assert p["coordinates"]["original_last_index"] == 8
        if raw == [0, 0]:
            assert p["span_reduction_log10"] is None
            assert p["error_normalization"]["energy_denominator"] == 0
        elif d == 0:
            assert p["span_reduction_log10"] == 0
        else:
            assert math.isclose(10**p["span_reduction_log10"],
                                (max(raw)-min(raw)) / (max(y)-min(y)))
