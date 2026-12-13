import hashlib
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify


def packed(block, denominator):
    verify.require(sys.byteorder == 'little', 'little endian host required')
    size = len(block)
    raw = bytearray(struct.pack('<q', size))
    for index, row in enumerate(verify.scaled(block, denominator)):
        entries = [(col, value) for col, value in row.items() if col >= index]
        raw.extend(struct.pack('<q', len(entries)))
        for col, value in entries:
            raw.extend(struct.pack('<qq', col, value))
    result = subprocess.run([sys.argv[1]], input=raw, stdout=subprocess.PIPE, check=True)
    verify.require(len(result.stdout) == 2*size*(size+1), 'incomplete factors')
    return hashlib.sha256(result.stdout).hexdigest()


if __name__ == '__main__':
    import json
    from itertools import product
    path = Path(sys.argv[2] if len(sys.argv)>2 else 'certificate.json')
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if len(sys.argv) == 2:
        verify.require(digest == verify.CERTIFICATE_SHA256, 'certificate checksum mismatch')
    data = json.loads(raw, parse_float=verify.reject, parse_constant=verify.reject)
    points, coupling = verify.validate(data)
    states = [state for state in product(range(4), repeat=len(points))
              if not sum(map(verify.magnetization.__getitem__, state))]
    hashes = []
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [(len(block), pool.submit(packed, block, data['denominator']))
                for block in verify.split(points, states, data['terms'])]
        for size, job in jobs:
            hashes.append(job.result())
            print('Gram block', size, hashes[-1], flush=True)
    if digest == verify.CERTIFICATE_SHA256:
        verify.require(hashes == verify.GRAM_SHA256, 'factor mismatch')
    print('PASS g =', coupling, 'certificate SHA-256', digest)
