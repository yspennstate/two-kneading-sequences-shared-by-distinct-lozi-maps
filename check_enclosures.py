#!/usr/bin/env python3
"""Replay the two Lozi certificates with exact rational endpoint arithmetic."""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    @classmethod
    def point(cls, value):
        value = Q(value)
        return cls(value, value)

    def __add__(self, other):
        if isinstance(other, Dual):
            return NotImplemented
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, Dual):
            return NotImplemented
        other = interval(other)
        ends = (self.lo * other.lo, self.lo * other.hi,
                self.hi * other.lo, self.hi * other.hi)
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.lo > 0 or self.hi < 0, "reciprocal interval contains zero"
        return Interval(1 / self.hi, 1 / self.lo)

    def __truediv__(self, other):
        return self * interval(other).reciprocal()

    def __rtruediv__(self, other):
        return other * self.reciprocal()

    def sqrt(self):
        assert self.lo >= 0
        scale = 1 << 48

        def lower_scaled(value):
            return isqrt((value.numerator << 96) // value.denominator)

        return Interval(Q(lower_scaled(self.lo), scale),
                        Q(lower_scaled(self.hi) + 1, scale))

    def absmax(self):
        return max(abs(self.lo), abs(self.hi))


def interval(value):
    return value if isinstance(value, Interval) else Interval.point(value)


@dataclass(frozen=True)
class Dual:
    value: Interval
    dr: Interval
    ds: Interval

    def __add__(self, other):
        other = dual(other)
        return Dual(self.value + other.value, self.dr + other.dr, self.ds + other.ds)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.dr, -self.ds)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = dual(other)
        return Dual(self.value * other.value,
                    self.dr * other.value + self.value * other.dr,
                    self.ds * other.value + self.value * other.ds)

    __rmul__ = __mul__

    def reciprocal(self):
        inverse = self.value.reciprocal()
        scale = -(inverse * inverse)
        return Dual(inverse, self.dr * scale, self.ds * scale)

    def __truediv__(self, other):
        return self * dual(other).reciprocal()

    def __rtruediv__(self, other):
        return other * self.reciprocal()

    def sqrt(self):
        root = self.value.sqrt()
        return Dual(root, self.dr / (2 * root), self.ds / (2 * root))


def dual(value):
    return value if isinstance(value, Dual) else Dual(interval(value), interval(0), interval(0))


def rationals(line):
    return tuple(map(Q, line.split()))


PAST_A = (-1, -1, 1)
PAST_B = (-1, 1, 1)
FUTURE_A = (1, -1, -1, -1, 1, 1)
FUTURE_B = (1, -1, -1, -1)
HALF_WIDTH = Q(1, 20_000_000)
FACE_SCALE = Q(1, 100_000_000)
CENTERS = (rationals('1.91676565 .12439137'), rationals('1.93201447 .18326521'))
INVERSES = ((rationals('.0961 -.4408'), rationals('.4834 -1.7128')),
            (rationals('-.1199 .3215'), rationals('-.3607 1.2899')))
FACE_CENTERS = (rationals('1.916765652668 .124391366559'),
                rationals('1.932014467029 .183265214718'))
FACE_MAPS = ((rationals('-.11894 -.38595'), rationals('-.59793 -1.49972')),
             (rationals('.14968 .26255'), rationals('.45030 1.05349')))
APPROXIMATIONS = (rationals('1.792374 .238429'), rationals('1.748749 .354071'))


def branch_trace(a, b, constant, last, before_last, signs):
    trace = [last]
    for sign in signs:
        before_last, last = last, constant - a * sign * last + b * before_last
        trace.append(last)
    return trace


def normalized_orbit(r, s, past, future):
    a, b, constant = r - s, r * s, 1 - s
    affine_slope = branch_trace(a, b, 0, 1, -1 / r, past)[-1]
    affine_constant = branch_trace(a, b, constant, 0, 1 / r, past)[-1]
    t = -affine_constant / affine_slope
    prezero = branch_trace(a, b, constant, t, (1 - t) / r, past)[:-1]
    postzero = branch_trace(a, b, constant, constant + b * prezero[-1], 0, future)
    return prezero, postzero


def normalized(r, s):
    a, b, constant = r - s, r * s, 1 - s
    u = 1 / (1 + r)
    pre_a, post_a = normalized_orbit(r, s, PAST_A, FUTURE_A)
    pre_b, post_b = normalized_orbit(r, s, PAST_B, FUTURE_B)
    v = 1 - b
    denominator = v * v + a * a
    p = constant * (v + a) / denominator
    n = constant * (v - a) / denominator
    m = 2 * b / (a + (a * a - 4 * b).sqrt())
    fa = post_a[6] - p - m * (post_a[5] - n)
    fb = post_b[4] - u - s * (post_b[3] - u)
    return (fa, fb), (pre_a, post_a, pre_b, post_b, p, n, m, u)


def sign_margins(r, scale, pre_a, post_a, pre_b, post_b):
    margins = {'A past cutoff': scale * pre_a[0] - (1 - r),
               'B past cutoff': scale * pre_b[0] - (1 - r)}
    for code, start, signs, coordinates in (
        ('A', -3, PAST_A, pre_a), ('B', -3, PAST_B, pre_b),
        ('A', 1, FUTURE_A, post_a), ('B', 1, FUTURE_B, post_b),
    ):
        for time, (sign, coordinate) in enumerate(zip(signs, coordinates), start):
            margins[f'{code} sign at {time:+d}'] = sign * coordinate
    return margins


def domain_margins(r, s):
    a, b = r - s, r * s
    return {'b': b, 'a sqrt(2)-b-2': a * interval(2).sqrt() - b - 2,
            '4-2a-b': 4 - 2 * a - b}


def tail_margins(post_a, post_b, p, n, m, u):
    distance = m * (post_a[5] - n).absmax()
    return {'A tail': Interval(min(p.lo, -n.hi), min(p.hi, -n.lo)) - distance,
            'B time +5': post_b[4], 'B fixed coordinate': u}


def determinant(matrix):
    (aa, ab), (ba, bb) = matrix
    return aa * bb - ab * ba


def dot(row, column):
    return sum(left * right for left, right in zip(row, column))


def floor_decimal(value, places=12):
    # The conversion is a certified downward rounding, even when value is negative.
    scale = 10 ** places
    scaled = value.numerator * scale // value.denominator
    magnitude = abs(scaled)
    return f'{"-" if scaled < 0 else ""}{magnitude // scale}.{magnitude % scale:0{places}d}'


def ceiling_decimal(value, places=12):
    assert value >= 0
    unit = Q(1, 10 ** places)
    ceiling = -((-value) // unit) * unit
    return floor_decimal(ceiling, places)


def show_range(name, value):
    assert value.lo >= 0
    print(f'  {name}: [{floor_decimal(value.lo)}, {ceiling_decimal(value.hi)}]')


def check_contractions():
    boxes = []
    for index, (center, inverse, approximate) in enumerate(
            zip(CENTERS, INVERSES, APPROXIMATIONS), 1):
        box = tuple(Interval(coordinate - HALF_WIDTH, coordinate + HALF_WIDTH)
                    for coordinate in center)
        boxes.append(box)
        r, s = box
        assert r.lo > 1 and 0 < s.lo and s.hi < 1
        det = determinant(inverse)
        assert det != 0
        print(f'Contraction square {index}, det(M)={det}')
        residuals, _ = normalized(Dual(r, interval(1), interval(0)),
                                  Dual(s, interval(0), interval(1)))
        columns = (tuple(item.dr for item in residuals), tuple(item.ds for item in residuals))
        row_bounds = [sum((int(i == j) - dot(row, column)).absmax()
                          for j, column in enumerate(columns)) for i, row in enumerate(inverse)]
        derivative_bound = max(row_bounds)
        center_residuals, _ = normalized(*map(interval, center))
        shift_bound = max(dot(row, center_residuals).absmax() for row in inverse) / HALF_WIDTH
        assert derivative_bound < Q('.01')
        assert derivative_bound + shift_bound < Q('.12')
        print(f'  ||DQ|| upper: {ceiling_decimal(derivative_bound)}')
        print(f'  shift/h upper: {ceiling_decimal(shift_bound)}')
        print(f'  self-map bound upper: {ceiling_decimal(derivative_bound + shift_bound)}')
        _, (pre_a, post_a, pre_b, post_b, p, n, m, u) = normalized(r, s)
        assert 0 < m.lo <= m.hi < 1 and p.lo > 0 and n.hi < 0
        margins = domain_margins(r, s)
        margins.update(sign_margins(r, 1, pre_a, post_a, pre_b, post_b))
        margins.update(tail_margins(post_a, post_b, p, n, m, u))
        smallest = min(margins, key=lambda name: margins[name].lo)
        assert margins[smallest].lo > Q('.069')
        for name, margin in margins.items():
            print(f'  {name} lower: {floor_decimal(margin.lo)}')
        for name, value, rounded in zip(('a', 'b'), (r - s, r * s), approximate):
            assert rounded - Q('.0000005') < value.lo <= value.hi < rounded + Q('.0000005')
            show_range(name, value)
    assert boxes[0][1].hi < boxes[1][1].lo
    return boxes


def original_orbit(a, b, r, ux, past, future):
    def backward(w):
        newer, current = 0, w
        trace = [w]
        for sign in reversed(past):
            newer, current = current, (newer - 1 + a * sign * current) / b
            trace.append(current)
        return trace

    def defect(w):
        _, _, x3, x4 = backward(w)
        return x4 - ux + (x3 - ux) / r

    j0 = defect(0)
    w = -j0 / (defect(1) - j0)
    prezero = list(reversed(backward(w)[:3]))
    postzero = branch_trace(a, b, 1, 1 + b * w, 0, future)
    return prezero, postzero


def original(r, s):
    a, b = r - s, r * s
    ux = 1 / (1 + a - b)
    pre_a, post_a = original_orbit(a, b, r, ux, PAST_A, FUTURE_A)
    pre_b, post_b = original_orbit(a, b, r, ux, PAST_B, FUTURE_B)
    v = 1 - b
    denominator = v * v + a * a
    p, n = (v + a) / denominator, (v - a) / denominator
    u_delta, v_delta = post_a[6] - p, post_a[5] - n
    ea = u_delta * u_delta - a * u_delta * v_delta + b * v_delta * v_delta
    eb = post_b[4] - ux - s * (post_b[3] - ux)
    return (ea, eb), (pre_a, post_a, pre_b, post_b, p, n, ux, u_delta, v_delta)


def transform(center, matrix, coordinates):
    return tuple(offset + FACE_SCALE * dot(row, coordinates)
                 for offset, row in zip(center, matrix))


def check_faces(boxes):
    square = Interval(Q(-1), Q(1))
    for i, (center, matrix, box) in enumerate(zip(FACE_CENTERS, FACE_MAPS, boxes), 1):
        det = determinant(matrix)
        assert det != 0
        r, s = transform(center, matrix, (square, square))
        for actual, outer in zip((r, s), box):
            assert outer.lo < actual.lo <= actual.hi < outer.hi
        print(f'Boundary square {i}, det(R)={det}')
        show_range('r', r)
        show_range('s', s)
        _, (pre_a, post_a, pre_b, post_b, p, n, ux, u_delta, v_delta) = original(r, s)
        ratio = u_delta / v_delta
        assert 0 < ratio.lo <= ratio.hi < 1
        show_range('U/V', ratio)
        show_range('|V|', -v_delta if v_delta.hi < 0 else v_delta)
        a, b = r - s, r * s
        m = 2 * b / (a + (a * a - 4 * b).sqrt())
        assert 0 < m.lo <= m.hi < 1 and p.lo > 0 and n.hi < 0
        margins = domain_margins(r, s)
        margins.update(sign_margins(r, 1 - s, pre_a, post_a, pre_b, post_b))
        margins.update(tail_margins(post_a, post_b, p, n, m, ux))
        smallest = min(margins, key=lambda name: margins[name].lo)
        assert margins[smallest].lo > 0
        print(f'  weakest non-face margin ({smallest}): {floor_decimal(margins[smallest].lo)}')
        for component, subdivisions in enumerate((1024, 128)):
            for sign in (-1, 1):
                fine = list(face_margins(center, matrix, component, sign, subdivisions))
                worst = min(item.lo for item in fine)
                assert worst > Q('1e-9')
                parents = list(face_margins(center, matrix, component, sign, subdivisions // 2))
                contains_zero = sum(item.lo <= 0 <= item.hi for item in parents)
                print(f'  E_{"AB"[component]} face {sign:+d}: {subdivisions} cells, '
                      f'signed lower {floor_decimal(worst, 15)}, '
                      f'parent cells containing zero {contains_zero}/{len(parents)}')
                assert contains_zero == len(parents)


def face_margins(center, matrix, component, sign, subdivisions):
    for cell in range(subdivisions):
        free = Interval(Q(-1) + Q(2 * cell, subdivisions),
                        Q(-1) + Q(2 * (cell + 1), subdivisions))
        coordinates = (interval(sign), free) if component == 0 else (free, interval(sign))
        residual, _ = original(*transform(center, matrix, coordinates))
        yield sign * residual[component]


def check_boundary_cases():
    r = Q(2)
    u = 1 / (1 + r)
    at_lower_cutoff = u + (1 - r - u) / (r * r)
    below_lower_cutoff = u + (1 - r - Q(1, 100) - u) / (r * r)
    above_lower_cutoff = u + (1 - r + Q(1, 100) - u) / (r * r)
    assert at_lower_cutoff == 0 and below_lower_cutoff < 0 < above_lower_cutoff
    zero_anchor = Q(0)  # The boundary t=0 leaves the earlier past positive and adds a zero at -3.
    assert u + (zero_anchor - u) / (r * r) > 0 and zero_anchor == 0
    s = Q(1, 5)
    a, b = r - s, r * s
    assert b > 0 and 2 * a + b == 4  # The strict domain excludes this boundary.
    z4, z5 = u - u / s, Q(0)
    assert z5 - u - s * (z4 - u) == 0  # The B residual alone permits a zero at +5.
    assert 1 - s - a * z5 + b * z4 == u * (1 - s) > 0
    small_root, large_root = Q(1, 16), Q(3, 2)
    a, b = small_root + large_root, small_root * large_root
    assert b > 0 and 2 * a * a > (2 + b) ** 2 and 2 * a + b < 4
    assert large_root ** 2 - a * large_root + b == 0 and large_root > 1 > small_root
    print('Boundary checks passed for the past cutoff, t=0, the strict domain,')
    print('the B residual at z5=0, and the extraneous large root of E_A.')


if __name__ == '__main__':
    print('Exact rational intervals, sqrt mesh 2^-48, deterministic, seed none.')
    check_boundary_cases()
    check_faces(check_contractions())
    print('All exact certificate inequalities passed.')
