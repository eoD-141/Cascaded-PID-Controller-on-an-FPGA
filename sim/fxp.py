"""Bit-exact fixed-point helpers shared by the golden model.

Every function here works on Python integers (arbitrary precision), and
each one has a one-to-one counterpart in the RTL:

  sat(x, w)          rtl/fxp_round_sat.v  symmetric saturation to w bits
  round_conv(x, f)   rtl/fxp_round_sat.v  convergent (half-to-even) >> f
  asr(x, n)          Verilog '>>>' on a signed value (floor division)

A value in format Qm.n is stored as the integer round(value * 2**n) in
m + n bits, two's complement.
"""

from __future__ import annotations


def smax(w: int) -> int:
    """Largest value of the symmetric w-bit range: 2^(w-1) - 1."""
    return (1 << (w - 1)) - 1


def sat(x: int, w: int) -> int:
    """Symmetric saturation to [-(2^(w-1)-1), 2^(w-1)-1].

    The most negative two's-complement code is never produced, so negating
    any saturated value can never wrap.
    """
    m = smax(w)
    if x > m:
        return m
    if x < -m:
        return -m
    return x


def is_sat(x: int, w: int) -> bool:
    return x > smax(w) or x < -smax(w)


def asr(x: int, n: int) -> int:
    """Arithmetic shift right (floor), same as Verilog >>> on signed."""
    return x >> n


def round_conv(x: int, f: int) -> int:
    """Convergent (round-half-to-even) removal of f fraction bits.

        y = (x + 2^(f-1) - 1 + x[f]) >>> f

    where x[f] is the lowest bit that is kept.
    """
    if f <= 0:
        return x << (-f)
    lsb = (x >> f) & 1
    return (x + (1 << (f - 1)) - 1 + lsb) >> f


def to_q(value: float, frac: int) -> int:
    """Quantize a real number to an integer with `frac` fraction bits,
    round-half-to-even (Python's round)."""
    return int(round(value * (1 << frac)))


def from_q(x: int, frac: int) -> float:
    return x / float(1 << frac)


def to_hex(x: int, w: int) -> str:
    """Two's-complement hex string of a w-bit value, for $readmemh."""
    if x < -(1 << (w - 1)) or x >= (1 << (w - 1)):
        raise ValueError(f"{x} does not fit in {w} signed bits")
    digits = (w + 3) // 4
    return format(x & ((1 << w) - 1), f"0{digits}X")


def from_hex(s: str, w: int) -> int:
    v = int(s, 16)
    if v >= 1 << (w - 1):
        v -= 1 << w
    return v


def fits(x: int, w: int) -> bool:
    return -(1 << (w - 1)) <= x < (1 << (w - 1))


def _selftest():
    # convergent rounding: ties go to even
    assert round_conv(0b0110, 2) == 2          # 1.5  -> 2
    assert round_conv(0b1010, 2) == 2          # 2.5  -> 2
    assert round_conv(0b1110, 2) == 4          # 3.5  -> 4
    assert round_conv(-0b0110, 2) == -2        # -1.5 -> -2
    assert round_conv(-0b1010, 2) == -2        # -2.5 -> -2
    assert round_conv(0b0101, 2) == 1          # 1.25 -> 1
    assert round_conv(0b0111, 2) == 2          # 1.75 -> 2
    assert round_conv(-0b0111, 2) == -2        # -1.75 -> -2
    # exhaustive check against exact rational rounding, small widths
    from fractions import Fraction
    for f in range(1, 6):
        for x in range(-300, 300):
            q = Fraction(x, 1 << f)
            fl = q.numerator // q.denominator
            rem = q - fl
            if rem > Fraction(1, 2) or (rem == Fraction(1, 2) and fl % 2):
                fl += 1
            assert round_conv(x, f) == fl, (x, f)
    assert sat(1 << 30, 24) == (1 << 23) - 1
    assert sat(-(1 << 30), 24) == -((1 << 23) - 1)
    assert sat(-(1 << 23), 24) == -((1 << 23) - 1)
    assert to_hex(-1, 24) == "FFFFFF" and from_hex("FFFFFF", 24) == -1
    assert to_hex(-(1 << 55) + 1, 56) == "80000000000001"


if __name__ == "__main__":
    _selftest()
    print("fxp self-test passed")
