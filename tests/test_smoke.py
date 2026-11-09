from oeis_fp.smoke import preprocess, classify, design

def test_depth():
    assert preprocess([0,1,2])[0] == 0
    assert preprocess([1,2,3])[0] == 1
    assert preprocess([3,4,5])[0] == 2

def test_period():
    assert classify([1,2]*4)["exact_period"] == 2
    assert classify([1,2,3]*2+[1,2])["exact_period"] is None

def test_design():
    for n in (8,32,64,128):
        for f in ("chebyshev","real_fourier","dct2","walsh","haar","hermite"):
            assert design(n,f,2).shape == (n,2)
        assert design(n,"cubic_spline",2) is None
