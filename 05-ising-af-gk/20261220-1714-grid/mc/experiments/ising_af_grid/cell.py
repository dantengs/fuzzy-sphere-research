"""Immutable cell identity. Every process uses one explicitly staged cell."""
from hashlib import sha256
import json

CONTRACT = '2ebd27efe9bb72ece2b3c2335e2c5699fe579adf1942aa0cff6d8c0813bcd9e0'
VERSION = 'ising-grid-r1'
LAYOUT = {2: (('L0+', 'L0-', 'L1-'), (2, 1, 1)),
          3: (('L0+', 'L1+', 'L2+', 'L0-', 'L1-', 'L2-'), (2, 1, 1, 2, 1, 1))}
GRID = ((4, .005), (8, .0025), (8, .005), (16, .0025))
CHAINS, BLOCKS, BATCH = 8, 64, 512
SEED = 2026122404


def canonical(x):
    return json.dumps(x, allow_nan=False, sort_keys=True, separators=(',', ':')).encode()


def cell(split, n, point):
    if (any(type(x) is not int for x in (split, n, point)) or split not in (0, 1)
            or n not in LAYOUT or not 0 <= point < 9):
        raise ValueError('cell index')
    return dict(version=VERSION, split=split, n=n, point=point,
                h_milli=(2844, 3160, 3476)[point//3], V0_milli=9500,
                V1_milli=(1800, 2000, 2200)[point%3])


def parse(data):
    x = json.loads(data)
    expected = cell(x['split'], x['n'], x['point'])
    if data != canonical(expected):
        raise ValueError('noncanonical cell')
    return expected


def config(x):
    parse(canonical(x))
    return sha256(canonical(dict(cell=x, contract=CONTRACT))).hexdigest()


def streams(x, grid):
    parse(canonical(x))
    if type(grid) is not int or grid not in range(len(GRID)):
        raise ValueError('grid index')
    return [[SEED, x['split'], x['n'], x['point'], grid, j] for j in range(CHAINS)]
