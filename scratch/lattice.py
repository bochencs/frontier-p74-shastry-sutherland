from collections import Counter
from itertools import product


def axis(point):
    return sum(point) % 2


def step(point, direction, sign):
    return tuple(value + sign * (index == direction) for index, value in enumerate(point))


def endpoint(point, sign):
    first, second = point
    return first + second + (1 + sign) // 2, first - second + (1 + sign * (2 * axis(point) - 1)) // 2


def triangles(points):
    for source in points:
        for sign in (-1, 1):
            yield source, step(source, axis(source), sign), -sign


def check(width, height):
    points = [((col + row) // 2, (col - row) // 2) for col in range(width)
              for row in range(height) if (col + row) % 2 == 0]

    def wrap(site):
        return site[0] % width, site[1] % height

    sites = set(product(range(width), range(height)))
    if Counter(wrap(endpoint(point, sign)) for point in points for sign in (-1, 1)) != Counter(sites):
        raise ValueError('dimer cover')
    bonds = Counter(frozenset((site, wrap(step(site, direction, 1)))) for site in sites for direction in range(2))
    actual = Counter(frozenset((wrap(endpoint(source, side)), wrap(endpoint(target, sign))))
                     for source, target, sign in triangles(points) for side in (-1, 1))
    if actual != bonds:
        raise ValueError('triangle cover')


def triangle_check():
    import itertools
    matrix = [[0] * 8 for _ in range(8)]
    for state in range(8):
        for first, second in itertools.combinations((1, 2, 4), 2):
            opposite = bool(state & first) != bool(state & second)
            matrix[state ^ (first + second) if opposite else state][state] += 1
    if any(sum(matrix[row][mid] * matrix[mid][col] for mid in range(8)) != 3 * matrix[row][col]
           for row in range(8) for col in range(8)):
        raise ValueError('4 h(1/2) is not three times a projector')
    if any(matrix[row][1] != matrix[row][2] for row in range(8)):
        raise ValueError('singlet')


if __name__ == '__main__':
    for sizes in product(range(4, 18, 2), repeat=2):
        check(*sizes)
    triangle_check()
    print('Exact covers and triangle square passed')
