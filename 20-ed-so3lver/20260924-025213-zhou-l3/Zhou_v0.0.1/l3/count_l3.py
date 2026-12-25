"""Independent exact dimensions of the six N=10 SU(2)^2 x SO(3) L=3 blocks."""

from collections import defaultdict

N = 10


def occupation_polynomials():
    dp = [{0: 1}] + [{} for _ in range(N)]
    for i in range(N):
        m2 = 2 * i - (N - 1)
        for k in range(i + 1, 0, -1):
            for q, count in tuple(dp[k - 1].items()):
                dp[k][q + m2] = dp[k].get(q + m2, 0) + count
    return dp


def convolve(a, b):
    out = defaultdict(int)
    for q, x in a.items():
        for r, y in b.items():
            out[q + r] += x * y
    return out


def count_dp():
    one = occupation_polynomials()
    segment = {}
    for spin in (0, 2, 4, 6):
        for population in range(2 * N + 1):
            if (population - spin) % 2:
                continue
            up, down = (population + spin) // 2, (population - spin) // 2
            if 0 <= up <= N and 0 <= down <= N:
                segment[population, spin] = convolve(one[up], one[down])
    f = {}
    for a in (0, 2, 4, 6):
        for b in (0, 2, 4, 6):
            for l in (3, 4):
                f[a, b, l] = sum(
                    ca * segment[2 * N - na, b].get(2 * l - qa, 0)
                    for na in range(2 * N + 1)
                    if (na, a) in segment and (2 * N - na, b) in segment
                    for qa, ca in segment[na, a].items()
                )
    return {
        (sa, sb): sum(
            sign * f[2 * sa + da, 2 * sb + db, 3 + dl]
            for da in (0, 2) for db in (0, 2) for dl in (0, 1)
            for sign in [(-1) ** ((da // 2) + (db // 2) + dl)]
        )
        for sa in range(3) for sb in range(sa, 3)
    }


def count_gaussian():
    # Independent q-binomial coefficient recurrence, then four-factor convolution.
    polys = [[1]]
    for m in range(1, N + 1):
        nxt = []
        for k in range(m + 1):
            p = [0] * (k * (m - k) + 1)
            if k < m:
                for i, x in enumerate(polys[k]):
                    p[i] += x
            if k:
                for i, x in enumerate(polys[k - 1]):
                    p[i + m - k] += x
            nxt.append(p)
        polys = nxt

    def multiply(x, y):
        z = [0] * (len(x) + len(y) - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                z[i + j] += a * b
        return z

    def weight(a, b, l):
        total = 0
        for na in range(2 * N + 1):
            nb = 2 * N - na
            if (na - a) % 2 or (nb - b) % 2:
                continue
            ks = ((na + a) // 2, (na - a) // 2,
                  (nb + b) // 2, (nb - b) // 2)
            if any(k < 0 or k > N for k in ks):
                continue
            width = sum(k * (N - k) for k in ks)
            if (width + 2 * l) % 2:
                continue
            index = (width + 2 * l) // 2
            p = [1]
            for k in ks:
                p = multiply(p, polys[k])
            if index < len(p):
                total += p[index]
        return total

    f = {(a, b, l): weight(a, b, l)
         for a in (0, 2, 4, 6) for b in (0, 2, 4, 6) for l in (3, 4)}
    return {
        (sa, sb): sum(
            (-1) ** ((da // 2) + (db // 2) + dl)
            * f[2 * sa + da, 2 * sb + db, 3 + dl]
            for da in (0, 2) for db in (0, 2) for dl in (0, 1)
        )
        for sa in range(3) for sb in range(sa, 3)
    }


if __name__ == "__main__":
    direct, gaussian = count_dp(), count_gaussian()
    assert direct == gaussian, (direct, gaussian)
    for pair, dim in direct.items():
        print(f"{pair[0]},{pair[1]},{dim}")
