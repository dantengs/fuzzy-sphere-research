## 1. Exact proposal support

Use the diagonal of the joint symmetry projector. A row is forbidden precisely when \(P_{L,X}[i,i]=0\), since this equals \(\|P_{L,X}e_i\|^2\). This covers orbital selection rules as well as exchange-forbidden double-occupancy strata.

### `trial.py`

After line 106 insert `hops = []`. After line 133, at the same indentation, insert

```python
hops.append((phase*(i+1), phase*(n-1-i)))
```

After line 138 insert

```python
    r, s = np.asarray(hops, dtype=np.int64).T
    K = (coo_matrix((s, (col, row)), shape=plus.T.shape).tocsr()
         @ coo_matrix((r, (row, col)), shape=plus.shape).tocsr())
    keep = np.zeros((3, size), dtype=bool)
    idx = np.arange(size)
    flip = np.argmax(abs(exchange), axis=0)
    sign = 1 - 2*(layers % 2)
    for mod in (2**48, 2**48-1):
        b = np.eye(size, dtype=np.int64)
        for j in range(1, n*n//4+1):
            if j != 2:
                b = (K @ b - j*(j+1)*b) % mod
        t = (K @ b) % mod
        for c, (ell, p) in enumerate(SECTORS):
            z = t if ell else 6*b-t
            keep[c] |= ((z.diagonal() +
                         p*sign*z[idx, flip]) % mod != 0)
```

Append `keep` to the return tuple at line 144 and unpacking tuple at line 316. Replace line 326 with

```python
            trials.append(np.where(keep[c, :, None], a, 0.))
```

### Independent `replay.py`

After line 91 insert `hops = []`. After line 109 insert

```python
hops.append((sign*(n-1-i), sign*(i+1)))
```

After line 114 insert

```python
    r, s = np.asarray(hops, dtype=np.int64).T
    K = (sparse.csr_matrix((s, (cols, rows)), shape=raising.T.shape)
         @ sparse.csr_matrix((r, (rows, cols)), shape=raising.shape))
    keep = []
    for ell, p in SECTORS:
        ok = np.zeros(m, dtype=bool)
        for mod in (2**49-1, 2**49+1):
            b = np.eye(m, dtype=np.int64) + p*x.astype(np.int64)
            for j in range(n*n//4, -1, -1):
                if j != ell:
                    b = (K @ b - j*(j+1)*b) % mod
            ok |= b.diagonal() != 0
        keep.append(ok)
```

Append `keep` at lines 127, 314, 259 and 336 to the return, unpacking, signature and call respectively. Immediately after line 271 insert

```python
            qr[~keep[c]] = 0
```

**Exactness.** Binomial diagonal similarity converts ladder coefficients to complementary integers and preserves projector diagonals. Replay uses the reciprocal similarity. Both evaluate the unnormalized projector polynomial over \(J=0,\ldots,\lfloor N^2/4\rfloor\). Each diagonal magnitude is bounded by \(2(16!)(17!)\), below either coprime modulus product. The intermediate bound \((56^2+272)(2^{49}+1)<2^{63}\) prevents overflow.

Only proposal masses change. Preserve uniform sampling, stored vectors, contractions and every legitimate weight.

## 2. Preregistered readback

Leave `evaluate.py:211,228` untouched. Separately record every signed margin \(S-E\) and \(S_{\rm primary}-S_{\rm diagnostic}\), original flag and operand ULPs. Flag near-boundary margins descriptively when their magnitude is within the sum of both existing replay uncertainty allowances, \(2\times10^{-9}(2+|a|+|b|)\).

Preregister independent directed-rounding reconstruction from original definitions at 128 and 256 bits. Classify strict failures as rounding-confirmed only with certified nonnegative margins or an analytic equality proof. Otherwise report unresolved or certified negative. Never modify acceptance, remove failures or promote diagnostics.

Dispatcher-confirmed branch. Static review only. No execution or real-data validation.
