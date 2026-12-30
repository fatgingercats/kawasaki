from __future__ import annotations

import math


def benjamini_hochberg(pvalues: list[float]) -> list[float]:
    n = len(pvalues)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvalues[i])
    adj = [1.0] * n
    running = 1.0
    for rank, idx in enumerate(reversed(order), start=1):
        i = n - rank + 1
        p = pvalues[idx]
        if p is None or (isinstance(p, float) and math.isnan(p)):
            value = 1.0
        else:
            value = min(1.0, p * n / i)
        running = min(running, value)
        adj[idx] = running
    return adj
