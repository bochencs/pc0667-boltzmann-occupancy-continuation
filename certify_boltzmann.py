"""Reproduce the algebra, geometry and quadrature checks for PC-000667."""

import json
import math
import random
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import sympy as sp


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def baseline():
    passed = []

    def check(condition, label):
        require(condition, label)
        passed.append(label)

    amplification = 8**64
    root = Fraction(1, 16 * amplification)
    delta_root = root**4 / (10000 * amplification)
    low = Fraction(4, 62) * Fraction(64, 63)**31 * Fraction(8, 7)**2
    high = amplification * (3 * root + 242 * delta_root**2 / root**3)
    check(low < Fraction(1, 4) and low + high < Fraction(1, 2),
          'exact loss absorption')
    check(Fraction(8, 62) * Fraction(8, 7)**2 < Fraction(1, 4),
          'uniform higher-weight majorant')
    radius, height, offset = sp.symbols('radius height offset', positive=True)
    plane = sp.integrate(2 * sp.pi * radius / (offset + radius**2)**32,
                         (radius, 0, sp.oo))
    check(sp.simplify(plane - sp.pi / (31 * offset**31)) == 0,
          'Carleman plane integral')
    speed = sp.Symbol('speed', positive=True)
    measure = 4 * sp.pi * height**2 * speed**3
    loss = sp.integrate(measure, (speed, 0, radius))
    gain = loss + sp.integrate(measure * (2 * radius**2 / speed**2 - 1),
                               (speed, radius, sp.sqrt(2) * radius))
    ray = sp.integrate(speed * height, (speed, 0, radius))
    check(gain == 2 * loss == 8 * sp.pi * ray**2,
          'ball gain from scattering angles agrees with ray formula')
    exponent = sp.Symbol('exponent', positive=True)
    check(sp.solve(4 - 3 / exponent, exponent) == [sp.Rational(3, 4)],
          'critical weak exponent for ball scaling')
    with mp.workdps(60):
        for degree in range(9):
            average = mp.quad(lambda angle: mp.legendre(degree, mp.cos(angle)),
                              [0, mp.pi / 2, mp.pi]) / mp.pi
            check(abs(average - mp.legendre(degree, 0)**2) < mp.mpf('1e-50'),
                  f'two-circle kernel, Legendre degree {degree}')
    require(len(passed) == 14, 'baseline count')
    return passed


def geometry():
    rng = random.Random(667)
    weights = [64, 65, 128, 1024, 10000]
    truncated = 0
    for index in range(30000):
        power = weights[index % len(weights)]
        root = math.sqrt(power)
        bracket = root * 10**rng.uniform(0.01, 5)
        output = (math.sqrt(bracket**2 - 1), 0, 0)
        radius = math.sqrt(bracket**2 / power - 1) * rng.random()**(1/3)
        cosine = rng.uniform(-1, 1)
        angle = rng.random() * math.tau
        transverse = radius * math.sqrt(1 - cosine**2)
        point = (radius * cosine, transverse * math.cos(angle),
                 transverse * math.sin(angle))
        delta = tuple(coord - base for coord, base in zip(point, output))
        distance = math.hypot(*delta)
        minimum = 1 + (output[0] * delta[0] / distance)**2
        require(math.hypot(1, *point) < bracket / root, 'low input')
        require(distance >= (1 - 1/root) * bracket, 'distance')
        require(minimum >= (1 - 1/power) * bracket**2, 'plane minimum')
        plane_radius = distance * 10**rng.uniform(-3, 3)
        speed = math.hypot(distance, plane_radius)
        cutoff = distance * 10**rng.uniform(-2, 2)
        factor = min(1, cutoff / speed)
        truncated += int(factor < 1)
        require(factor <= min(1, cutoff / distance), 'truncation')
        ratio = (4 / (power - 2) * (minimum / bracket**2)**(1 - power/2)
                 * (bracket / distance)**2 * factor / min(1, cutoff / distance))
        require(ratio < 0.25, 'low absorption')
    require(0 < truncated < 30000, 'both cutoff regimes')
    return dict(seed=667, cases=30000, weights=weights, truncated=truncated)


def funk_square():
    with mp.workdps(70):
        nodes = 80
        angles = [mp.pi * (2 * index + 1) / (2 * nodes) for index in range(nodes)]
        samples = []
        for angle in angles:
            kernel = 1 / (2 * mp.pi**2 * mp.sin(angle))
            area = 2 * mp.pi * mp.sin(angle) * mp.pi / nodes
            samples.append((mp.cos(angle), kernel * area))
        for degree in range(65):
            value = mp.fsum(weight * mp.legendre(degree, cosine)
                            for cosine, weight in samples)
            require(abs(value - mp.legendre(degree, 0)**2) < mp.mpf('1e-60'),
                    f'Funk square degree {degree}')
    return dict(nodes=nodes, decimal_digits=70, degrees=[0, 64],
                absolute_error_below='1e-60')


def radial():
    ratios = {}
    with mp.workdps(70):
        previous = 0
        for text, target in [('0.1', '0.655329'), ('0.01', '0.995743'),
                             ('0.001', '0.999957')]:
            radius = mp.mpf(text)
            ray = mp.quad(lambda speed: speed / (1 + speed**2)**32, [0, radius])
            loss = mp.quad(lambda speed: speed**3 / (1 + speed**2)**32, [0, radius])
            ratio = (8 * ray**2 - 4 * loss) / radius**4
            require(previous < ratio < 1 and abs(ratio - mp.mpf(target)) < mp.mpf('5e-7'),
                    'weighted radial ratio ' + text)
            ratios[text] = mp.nstr(ratio, 16)
            previous = ratio
    return ratios


def profiles():
    delta = (Fraction(1, 16 * 8**64)**4 / (10000 * 8**64))**3
    volume_cap = Fraction(88, 21)
    shells = 32
    lower = upper = Fraction(0)
    for index in range(shells):
        radius = Fraction(2**index)
        level = (1 + radius**2)**-2
        require(level**3 * (radius**3)**4 <= 1, 'bounded cubed weak norm')
        shell = ((2 * radius)**4 - radius**4) / 4
        lower += shell / (1 + (2 * radius)**2)**2
        upper += shell * level
        count = index + 1
        require(Fraction(3, 20) * count <= lower <= upper <= Fraction(15, 4) * count,
                'linear growth in dyadic shell count')
        copies = 8**count
        gap = 2 * (2**count) * (volume_cap / delta) + 2
        require(delta * ((gap - 2) / 2)**3 > volume_cap * copies,
                'eligible ball meets at most one support')
        require((volume_cap * copies / delta)**4 / copies**4 == (volume_cap / delta)**4,
                'single-support cubed occupancy cap')
        require(Fraction(copies)**4 == (16**count)**3, 'cubed weak norm of copies')
        epsilon = 1 / radius
        height = epsilon**-4
        require(height**3 * (epsilon**3)**4 == 1 and height * epsilon**3 == radius,
                'shrinking profile weak norm and mass')
    return dict(dyadic_shells=shells, copy_scales=shells, shrinking_scales=shells,
                arithmetic='rational')


def main():
    result = dict(baseline=baseline(), geometry=geometry(), funk_square=funk_square(),
                  radial_net_over_ball=radial(), profiles=profiles(), status='passed')
    destination = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    destination.parent.mkdir(exist_ok=True)
    destination.write_bytes((json.dumps(result, indent=2, sort_keys=True) + '\n').encode())
    print('All checks passed: results/certificate.json')


if __name__ == '__main__':
    main()
