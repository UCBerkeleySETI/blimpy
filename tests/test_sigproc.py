from blimpy.io import sigproc
import blimpy as bl
from tests.data import voyager_fil, voyager_h5
import numpy as np
import os
from astropy.coordinates import Angle


def test_sigproc_is_fil():
    """ Check that the is_fil function works """

    assert sigproc.is_filterbank(voyager_h5) is False
    assert sigproc.is_filterbank(voyager_fil) is True


def test_sigproc_generate_headers():
    """ Test if you can generate headers OK from files """
    a = bl.Waterfall(voyager_h5)
    b = bl.Waterfall(voyager_fil)
    sigproc.generate_sigproc_header(a)
    sigproc.generate_sigproc_header(b)

def test_sigproc_angle_roundtrip():
    """ Check that angles keep their sign and value in sigproc format """

    cases = [(-0.93086, 'deg'), (-0.2039, 'deg'), (-0.001, 'deg'),
             (-4.2214, 'deg'), (0.5, 'deg'), (17.21, 'hourangle'),
             # Fractional seconds below 1e-4, which str() prints as 7.332e-05
             (7.680555575921883, 'hourangle')]
    for value, unit in cases:
        packed = sigproc.to_sigproc_angle(Angle(value, unit=unit))
        decoded = sigproc.fil_double_to_angle(np.frombuffer(packed)[0])
        assert np.isclose(decoded, value, rtol=0, atol=1e-6), (value, decoded)

def test_fil_write():
    try:
        a = bl.Waterfall(voyager_h5)
        b = bl.Waterfall(voyager_fil)

        a.write_to_fil('test.fil')
        b.write_to_fil('test2.fil')

        c = bl.Waterfall('test.fil')
        d = bl.Waterfall('test2.fil')

        for key in a.header.keys():
            if key != 'DIMENSION_LABELS':
                assert a.header[key] == c.header[key]
                assert key in c.header.keys()
                assert a.header[key] == d.header[key]
                assert key in d.header.keys()

        assert np.allclose(a.data, c.data)
        assert np.allclose(a.data, d.data)
    except AssertionError:
        print(key, a.header[key], b.header[key], c.header[key], d.header[key])
        raise

    finally:
        os.remove('test.fil')
        os.remove('test2.fil')

if __name__ == "__main__":
    test_sigproc_is_fil()
    test_sigproc_generate_headers()
    test_sigproc_angle_roundtrip()
    test_fil_write()
