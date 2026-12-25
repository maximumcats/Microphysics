"""One unit step with analytical alpha for two small linear systems."""
from math import exp, expm1, sqrt


def alpha(z):
    return -1/expm1(-z) - 1/z


def correct(initial, endpoint, predicted, z):
    a = alpha(z)
    return predicted + ((1-a)*initial + a*endpoint - predicted)/(1+a*z)


def pair(z):
    # A <-> B with rates z. Advance the imbalance A - B, starting at 1.
    a = alpha(z)
    p = 1 - 2*z/(1+a*z)
    residual = -2*z*(1-a+a*p) - (p-1)
    plain = p + residual/(1+a*z)
    relaxed = p + residual/(1+2*a*z)
    extent = z/(1+2*z*alpha(2*z))
    progress = 1 - 2*correct(z, z*(1-2*extent), extent, 2*z)
    assert abs(progress - exp(-2*z)) < 1.e-13
    return exp(-2*z), p, plain, relaxed, progress


def leakage(z, slow=0.01):
    # A <-> B -> C, initially (1/2, 1/2, 0). C' = slow B.
    # Eigenvalues of the A,B block. Use their product to avoid cancellation.
    fast_root = -(2*z + slow + sqrt(4*z*z + slow*slow))/2
    slow_root = z*slow/fast_root
    fast_weight = (-slow/2 - slow_root)/(fast_root - slow_root)
    exact = -fast_weight*expm1(fast_root) - (1-fast_weight)*expm1(slow_root)
    # Initially the fast reaction has zero net flux, so only B -> C moves.
    def advance(rate):
        dc = (slow/2)/(1+alpha(rate)*rate)
        return correct(slow/2, slow*(0.5-dc), dc, rate)
    return exact, advance(slow), advance(z+slow)


if __name__ == "__main__":
    print("kh,exact_imbalance,predict,plain,relaxed,progress,exact_C,progress_C,shared_C")
    for z in (0.01, 0.1, 1, 10, 1000):
        print(z, *pair(z), *leakage(z), sep=",")
