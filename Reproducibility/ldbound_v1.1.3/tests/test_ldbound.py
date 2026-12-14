"""Unit tests for ldbound."""
import math
from ldbound.core import PairInput, conditional_2snp, evaluate_pair, frequency_bounds


def test_c6_c7_decode_smp():
    # Exact deCODE SMP C6 and C7 values
    c6 = PairInput(
        beta1=-2.4443, se1=0.115345, eaf1=0.00133,
        beta2=-0.9638, se2=0.073580, eaf2=0.00270,
        r_ref=0.773046,
    )
    res_c6 = evaluate_pair(c6, n_tests=4)
    assert math.isclose(res_c6.r_min, -0.00189882, abs_tol=1e-5)
    assert math.isclose(res_c6.r_max, 0.70136784, abs_tol=1e-5)
    assert res_c6.stable1 is True and res_c6.sign1 == -1
    assert res_c6.stable2 is False and res_c6.sign2 == 0
    assert math.isclose(res_c6.r_point2, 0.5614, abs_tol=1e-3)
    assert res_c6.ref_oob is True
    assert res_c6.gate_status1 == "PASS_STABLE"

    c7 = PairInput(
        beta1=-1.9668, se1=0.120413, eaf1=0.00133,
        beta2=-1.9352, se2=0.076202, eaf2=0.00270,
    )
    res_c7 = evaluate_pair(c7, n_tests=4)
    assert res_c7.stable1 is False
    assert res_c7.stable2 is True and res_c7.sign2 == -1
    assert res_c7.r_zero_interval1 is not None
    assert math.isclose(res_c7.r_zero_interval1[0], 0.5505, abs_tol=1e-3)


def test_tbc1d23_sign_reversal():
    tbc = PairInput(
        beta1=-0.1467, se1=0.0065, eaf1=0.5846,
        beta2=-0.0106, se2=0.0072, eaf2=0.2696,
        r_ref=0.426,
    )
    res = evaluate_pair(tbc)
    assert res.stable1 is True and res.sign1 == -1
    assert res.stable2 is False
    assert res.r_point2 is not None and math.isclose(res.r_point2, 0.0651, abs_tol=1e-3)
    assert res.ref_oob is False


def test_conditional_identity():
    b1, b2, r, s = -2.4443, -0.9638, 0.5, 1.4238
    t1, t2 = conditional_2snp(b1, b2, r, s)
    # Invert back to marginals
    assert math.isclose(t1 + r * s * t2, b1, abs_tol=1e-12)
    assert math.isclose(t2 + r * (t1 / s), b2, abs_tol=1e-12)


if __name__ == "__main__":
    test_c6_c7_decode_smp()
    test_tbc1d23_sign_reversal()
    test_conditional_identity()
    print("ALL LDBOUND UNIT TESTS PASSED!")
