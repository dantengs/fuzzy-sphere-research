"""Validate every timing row without recording synthetic tensor values."""
import math


def check(rows):
    if [r['depth'] for r in rows] != [2,4,4,8]*2:
        raise ValueError('schedule')
    for r in rows:
        if (len(r['steps']) != r['depth'] or r['pairs'] != 32768
                or r['exponentials'] != 1024*r['depth']):
            raise ValueError('operation count')
        times = [r[k] for k in ('apply','contraction','reduction')]
        for a,b in r['steps']:
            times.extend([a,b])
        if not all(math.isfinite(t) and t >= 0 for t in times):
            raise ValueError('clock')
    if sum(r['exponentials'] for r in rows) != 36864:
        raise ValueError('incomplete')


def self_test():
    row = lambda d: dict(depth=d, pairs=32768, exponentials=1024*d,
                         steps=[[.1,.2]]*d, apply=.1, contraction=.2, reduction=.1)
    rows = [row(d) for d in [2,4,4,8]*2]
    check(rows)
    for bad in (rows[:-1], [dict(rows[0], pairs=0)]+rows[1:],
                [dict(rows[0], reduction=float('nan'))]+rows[1:]):
        try:
            check(bad)
        except ValueError:
            continue
        raise AssertionError('accepted malformed fixture')


if __name__ == '__main__':
    self_test()
