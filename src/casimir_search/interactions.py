"""Irreducible contributions of subsets by inclusion–exclusion."""

import numpy as np


def subset_terms(count, evaluate):
    """Yield the mask, full value and contribution remaining after proper subsets."""
    terms = {}
    for mask in range(1, 1 << count):
        group = (mask >> np.arange(count)) & 1 == 1
        value = evaluate(group)
        correction = sum(
            (v for code, v in terms.items() if code & mask == code),
            start=np.zeros_like(value),
        )
        terms[mask] = value - correction
        yield mask, value, terms[mask]
