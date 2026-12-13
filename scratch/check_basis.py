import sys
from collections import Counter
from itertools import product
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify import act, require


def components(state):
    vectors = ({(1, 0): 1, (0, 1): -1}, {(1, 1): 1},
               {(1, 0): 1, (0, 1): 1}, {(0, 0): 1})
    return {left + right: first * second
            for left, first in vectors[state[0]].items()
            for right, second in vectors[state[1]].items()}


def physical(factor, points, state):
    result = Counter()
    if factor[0] == 'n':
        pairs = [(0, 1, 1)]
    else:
        pairs = [(first, second, 1 if factor[0] == 't' else
                  (3-2*(second-1))*(points[0][0]-points[1][0]))
                 for first, second in product((0, 1), (2, 3))]
    for spins, value in components(state).items():
        for first, second, sign in pairs:
            swapped = list(spins)
            swapped[first], swapped[second] = swapped[second], swapped[first]
            result[tuple(swapped)] += 2*sign*value
            result[spins] -= sign*value
        if factor[0] == 'n':
            result[spins] += 3*value
    return result


def check():
    states = list(product(range(4), repeat=2))
    for step in (-1, 1):
        points = [(0, 0), (step, 0)]
        for factor in [('n', 0), ('t', 0, 1), ('d', 0, 1)]:
            for state in states:
                vector = physical(factor, points, state)
                actual = dict(act(state, factor, points))
                for dest in states:
                    overlap = sum(vector[spins]*value for spins, value in components(dest).items())
                    norm = len(components(state))*len(components(dest))
                    predicted = 4*actual.get(dest, 0)
                    require(not predicted or isqrt(norm)**2 == norm, 'normalization')
                    require(overlap == predicted*isqrt(norm), 'spin matrix mismatch')
    print('All two-dimer entries match the spin swap formula')


if __name__ == '__main__':
    check()
