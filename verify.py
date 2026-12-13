import hashlib
import json
import sys
import struct
from concurrent.futures import ProcessPoolExecutor
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt
from operator import itemgetter
from pathlib import Path


CERTIFICATE_SHA256 = '6ca051f822af9b50bf76d5f37aac025604ead830cbbd6fde5fd4e72c80be8c8d'
GRAM_SHA256 = [
    'ab9173d433755c42d468323310bc783282e4134cb960e4d2cade2d3d31e93a6a',
    '15a50aae06462da5e43c189101b5dd46153232853620992628d75faebba67704',
    '6a8aca1be6ce0b10e760e32bf4d2653c4a9752c73baaf332313e40b7a4ff302a',
    'd8ee9f734749939627221d10be5812bb8b691ee9eafda03d6eadb5a5bba87fb0',
    '91ba845f5a03be3a770fb2a09a93e29033c3a3e3c81e7d173ae1588eb655bd53',
    '61e36e9472fa4527a38f64dac24b08ca2ba0921564d0a2e758803163f44dc797',
    '3b27a568032bb8d7152d3979b2af45cfe39fbae2c3b2e47e0c8b78ba0fae7c03',
    '8bbd3c062c7acc29fb6c93e27bcedcdbfc9a981975aaaab8dcacfccbd70ff501',
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reject(value):
    raise ValueError(value)


def axis(point):
    return sum(point) % 2


def check_cell():
    def endpoint(point, sign):
        first, second = point
        return (first+second+(1+sign)//2,
                first-second+(1+(2*axis(point)-1)*sign)//2)

    sites = Counter()
    bonds = Counter()
    for source in ((0, 0), (1, 0)):
        for side in (-1, 1):
            site = endpoint(source, side)
            sites[tuple(coord % 2 for coord in site)] += 1
            for step in (-1, 1):
                target = list(source)
                target[axis(source)] += step
                tip = endpoint(target, -step)
                delta = tuple(end-start for start, end in zip(site, tip))
                require(sum(map(abs, delta)) == 1, 'not a square edge')
                start = min(site, tip)
                bonds[start[0] % 2, start[1] % 2, int(delta[0] == 0)] += 1
    require(sites == Counter(product(range(2), repeat=2)), 'site cover')
    require(bonds == Counter(product(range(2), repeat=3)), 'edge cover')


def orbit(points, word):
    anchor = points[word[0][1]]
    images = []
    for first, second in product((-1, 1), repeat=2):
        def transform(index):
            point = points[index]
            along = axis(anchor)
            return (first * (point[along] - anchor[along]),
                    second * (point[1-along] - anchor[1-along]))
        images.append(tuple((tag, *map(transform, indices)) for tag, *indices in word))
    return min(images)


def validate(data):
    check_cell()
    points = list(map(tuple, data['points']))
    require(len(points) == len(set(points)) in (7, 9), 'cluster size')
    require(all(len(point) == 2 and all(type(coord) is int and abs(coord) <= 2 for coord in point)
                for point in points), 'coordinates')
    denominator = data['denominator']
    require(type(denominator) is int and denominator > 0, 'denominator')
    require(all(type(value) is int for value in data['g']), 'coupling')
    coupling = Fraction(*data['g'])
    require(coupling >= Fraction(63, 100), 'coupling below threshold')
    balance = Counter()
    for weight, word in data['terms']:
        require(type(weight) is int and 1 <= len(word) <= 6, 'invalid term')
        for tag, *indices in word:
            require(tag in ('n', 't', 'd') and len(indices) == (1 if tag == 'n' else 2), 'factor')
            require(all(type(index) is int and 0 <= index < len(points) for index in indices), 'index')
            if tag != 'n':
                require(indices[0] != indices[1], 'self edge')
            if tag == 'd':
                source, target = map(points.__getitem__, indices)
                along = axis(source)
                require(abs(source[along]-target[along]) == 1 and source[1-along] == target[1-along], 'arrow')
        balance[orbit(points, word)] += weight
    reference = [(0, 0), (1, 0)]
    for tag in ('n', 't', 'd'):
        key = orbit(reference, [[tag, 0] if tag == 'n' else [tag, 0, 1]])
        balance[key] -= denominator * (1 if tag == 'n' else coupling)
    require(not any(balance.values()), 'lattice sum mismatch')
    return points, coupling


magnetization = (0, 1, 0, -1)


def act(state, factor, points):
    tag, first, *rest = factor
    left = state[first]
    if not left:
        return
    if tag == 'n':
        yield state, 1
        return
    second, = rest
    right = state[second]
    if tag == 't':
        if not right:
            return
        diagonal = magnetization[left]*magnetization[right]
        if diagonal:
            yield state, diagonal
        moves = [(left+step, right-step, 1) for step in (-1, 1)
                 if 1 <= left+step <= 3 and 1 <= right-step <= 3]
    else:
        along = axis(points[first])
        sign = points[first][along]-points[second][along]
        if right in (0, 2) and magnetization[left]:
            changed = list(state)
            changed[second] = 2-right
            yield tuple(changed), sign*magnetization[left]
        moves = []
        if left > 1 and right in (0, 1):
            moves.append((left-1, 3 if not right else 0, sign if not right else -sign))
        if left < 3 and right in (0, 3):
            moves.append((left+1, 1 if not right else 0, -sign if not right else sign))
    for new_left, new_right, weight in moves:
        changed = list(state)
        changed[first], changed[second] = new_left, new_right
        yield tuple(changed), weight


def local_tables(points, terms):
    groups = defaultdict(list)
    for weight, word in terms:
        support = sorted({index for _, *indices in word for index in indices})
        require(len(support) <= 4, 'unsupported word size')
        local = [(tag, *(support.index(index) for index in indices)) for tag, *indices in word]
        groups[tuple(support)].extend(((weight, local), (weight, local[::-1])))
    for support, expanded in groups.items():
        local_points = [points[index] for index in support]
        table = {}
        for state in product(range(4), repeat=len(support)):
            result = Counter()
            for weight, word in expanded:
                parts = [(state, weight)]
                for factor in word:
                    parts = [(dest, value*sign) for current, value in parts
                             for dest, sign in act(current, factor, local_points)]
                    if not parts:
                        break
                for dest, value in parts:
                    result[dest] += value
            key = state[0] if len(support) == 1 else state
            table[key] = [(sum((end-start) << (2*pos) for pos, start, end in zip(support, state, dest)), value)
                          for dest, value in result.items() if value]
        yield itemgetter(*support), table


def matrix(points, terms, states, reps):
    codes = [sum(value << (2*pos) for pos, value in enumerate(state)) for state in states]
    lookup = {code: index for index, code in enumerate(codes)}
    rows = [defaultdict(int) for state in states]
    for select, table in local_tables(points, terms):
        for index in [0]+reps:
            row = rows[index]
            code = codes[index]
            for offset, value in table[select(states[index])]:
                row[lookup[code+offset]] += value
    require(not any(rows[0].values()), 'vacuum leakage')
    return rows


def split(points, states, terms):
    lookup = {state: index for index, state in enumerate(states)}
    actions = []
    for first, second, flip in product((-1, 1), (-1, 1), range(2)):
        image = [(first*col, second*row) for col, row in points]
        if set(image) != set(points):
            continue
        perm = list(map(points.index, image))
        signs = [(-1 if flip else 1)*(first if axis(point) else second) for point in points]
        swap = (0, 3, 2, 1) if flip else (0, 1, 2, 3)
        action = []
        for state in states:
            dest = tuple(swap[state[index]] for index in perm)
            parity = sum(sign < 0 and not value for sign, value in zip(signs, state))
            action.append((lookup[dest], (-1)**parity))
        actions.append((first, second, flip, action))
        def transformed(permutation):
            result = Counter()
            for weight, word in terms:
                key = tuple((tag, *(permutation[index] for index in indices)) for tag, *indices in word)
                key = tuple((tag, *sorted(indices)) if tag=='t' else (tag,*indices) for tag,*indices in key)
                if all(factor[0]=='n' for factor in key):
                    key = tuple(sorted(key))
                result[key] += weight
            return result
        require(transformed(perm) == transformed(range(len(points))), 'not invariant')
    reps = [index for index in range(1, len(states))
            if min(action[index][0] for *_, action in actions) == index]
    rows = matrix(points, terms, states, reps)
    seen = set()
    dimension = 0
    for horizontal, vertical, spin in product(range(2), repeat=3):
        character = tuple(first**horizontal * second**vertical * (-1)**(flip*spin)
                          for first, second, flip, _ in actions)
        if character in seen:
            continue
        seen.add(character)
        columns = {}
        basis = []
        for rep in reps:
            vector = Counter()
            for sign, (*_, action) in zip(character, actions):
                dest, phase = action[rep]
                vector[dest] += sign*phase
            if vector[rep]:
                for dest, value in vector.items():
                    columns[dest] = (len(basis), value//vector[rep])
                basis.append((rep, len(vector)))
        dimension += len(basis)
        block = []
        for rep, size in basis:
            row = defaultdict(int)
            for other, value in rows[rep].items():
                if other in columns:
                    col, sign = columns[other]
                    row[col] += size*sign*value
            block.append(row)
        require(all(block[col].get(index, 0) == value for index, row in enumerate(block)
                    for col, value in row.items()), 'asymmetric block')
        yield block
    require(dimension == len(states)-1, 'incomplete basis')


def scaled(block, denominator):
    for index, row in enumerate(block):
        values = {col: (value << 60)//(16*denominator) for col, value in row.items()}
        values[index] = values.get(index, 0)-len(block)
        require(max(map(abs, values.values())) < 1 << 61, 'packing input')
        yield values


def gram(block, denominator):
    size = len(block)
    require(size < 10000, 'packing dimension')
    bias = 1 << 63
    packed = [0]*size
    diagonal = [0]*size
    squares = [0]*size
    digest = hashlib.sha256()
    for index, row in enumerate(scaled(block, denominator)):
        width = size-index
        raw = struct.pack('<%dQ'%width, *(bias+row.get(col, 0) for col in range(index, size)))
        remainder = (int.from_bytes(raw, 'little')-packed[index]).to_bytes(8*width, 'little')
        values = [value-bias for value in struct.unpack('<%dQ'%width, remainder)]
        pivot = values[0]-diagonal[index]
        require(pivot > 0, 'nonpositive pivot')
        reserve = 1+width*isqrt(pivot)//2
        require(pivot > reserve, 'insufficient pivot margin')
        root = isqrt(pivot-reserve)
        factors = [root]+[(value+root//2)//root for value in values[1:]]
        require(max(map(abs, factors)) < 1 << 31, 'packing factor')
        digest.update(struct.pack('<%di'%width,*factors))
        tail = 0
        for offset in range(width-1, 0, -1):
            factor = factors[offset]
            tail = (tail << 64)+factor
            dest = index+offset
            squares[dest] += factor*factor
            require(squares[dest] < 1 << 62, 'packing sum')
            diagonal[dest] += abs(values[offset]-root*factor)
            if factor:
                packed[dest] += factor*tail
        require(pivot-root*root > sum(abs(value-root*factor) for value, factor in zip(values[1:], factors[1:])), 'Gram residual')
    return digest.hexdigest()


def main(path=None):
    published = path is None
    if published:
        path = Path(__file__).with_name('certificate.json')
    raw = Path(path).read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if published:
        require(digest == CERTIFICATE_SHA256, 'certificate checksum mismatch')
    data = json.loads(raw, parse_float=reject, parse_constant=reject)
    points, coupling = validate(data)
    states = [state for state in product(range(4), repeat=len(points)) if not sum(map(magnetization.__getitem__, state))]
    hashes = []
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs = [(len(block), pool.submit(gram, block, data['denominator']))
                for block in split(points, states, data['terms'])]
        for size, job in jobs:
            hashes.append(job.result())
            print('Gram block', size, hashes[-1], flush=True)
    if digest == CERTIFICATE_SHA256:
        require(hashes == GRAM_SHA256, 'factor mismatch')
    print('PASS g =', coupling, 'certificate SHA-256', digest)


if __name__ == '__main__':
    main(*sys.argv[1:])
