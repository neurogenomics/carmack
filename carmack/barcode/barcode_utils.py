from collections.abc import Mapping
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def hamming_distance(a: np.ndarray, b: np.ndarray) -> int:
    """
    Calculate the Hamming distance between two arrays.

    Args:
        a (np.ndarray): First array (1D, same length as b).
        b (np.ndarray): Second array (1D, same length as a).

    Returns:
        int: Number of positions where a and b differ.
    """
    if len(a) != len(b):
        raise ValueError("Sequences must have equal length.")
    if a.ndim != 1 or b.ndim != 1:
        raise ValueError("Arrays must be 1D.")
    return int(np.count_nonzero(a != b))


def precompute_myers_masks(pattern: str) -> dict[str, int]:
    """Precompute character bitmasks for Myers' bit-parallel edit-distance algorithm.

    Args:
        pattern: Pattern sequence (without wildcards).

    Returns:
        Mapping of each distinct character in ``pattern`` to its positional bitmask.
    """
    peq: dict[str, int] = {}
    for idx, ch in enumerate(pattern):
        peq[ch] = peq.get(ch, 0) | (1 << idx)
    return peq


def has_bounded_substring_match_precomputed(
    text: str,
    peq: Mapping[str, int],
    pattern_len: int,
    max_errors: int,
) -> bool:
    """Return whether any substring of ``text`` is within ``max_errors`` edits of pattern.

    Uses Myers' (1999) bit-parallel semi-global dynamic programming recurrence
    (free start and free end in ``text``, exact Levenshtein distance against a
    pure-alphabet pattern with precomputed ``peq`` bitmasks). Assumes neither
    ``text`` nor the pattern contains wildcards.

    Args:
        text: Pure-alphabet text region to scan.
        peq: Precomputed character bitmasks from :func:`precompute_myers_masks`.
        pattern_len: Length of the pattern sequence.
        max_errors: Maximum allowed Levenshtein distance.

    Returns:
        True if there exists ``0 <= s <= e <= len(text)`` with
        ``edit_distance(text[s:e], pattern, n_matches_any=False) <= max_errors``.
    """
    if pattern_len <= max_errors:
        return True
    if not text:
        return False

    all_ones = (1 << pattern_len) - 1
    pv = all_ones
    mv = 0
    score = pattern_len
    high_bit = 1 << (pattern_len - 1)

    for ch in text:
        eq = peq.get(ch, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & all_ones)
        mh = pv & xh
        if ph & high_bit:
            score += 1
        elif mh & high_bit:
            score -= 1
            if score <= max_errors:
                return True
        # Semi-global free start in text: row-0 horizontal delta is 0 (no `| 1`).
        ph = (ph << 1) & all_ones
        mh = (mh << 1) & all_ones
        pv = mh | (~(xv | ph) & all_ones)
        mv = ph & xv

    return score <= max_errors


def edit_distance(seq1: str, seq2: str, n_char: str = "N", n_matches_any: bool = True) -> int:
    """
    Calculate the Levenshtein (edit) distance between two sequences.

    Uses Myers' (1999) bit-parallel word-level dynamic programming algorithm
    with symmetric wildcard support when ``n_matches_any`` is True.

    Parameters:
    -----------
    seq1 : str
        First sequence
    seq2 : str
        Second sequence
    n_char : str, optional
        Character to treat as wildcard (default: 'N')
    n_matches_any : bool, optional
        If True, n_char matches any character with cost 0 (default: True)
        If False, n_char is treated as a regular character

    Returns:
    --------
    int
        The Levenshtein distance between seq1 and seq2

    Examples:
    ---------
    >>> edit_distance("ACGT", "ACNT")
    0  # N matches T with no penalty

    >>> edit_distance("ACGT", "ACNT", n_matches_any=False)
    1  # N is treated as a different character from T

    >>> edit_distance("kitten", "sitting")
    3
    """
    if seq1 == seq2:
        return 0

    m, n = len(seq1), len(seq2)
    if m == 0:
        return n
    if n == 0:
        return m

    # Put the shorter sequence in the bit-vector pattern.
    if m > n:
        seq1, seq2 = seq2, seq1
        m, n = n, m

    all_ones = (1 << m) - 1
    wildcard_mask = 0
    peq: dict[str, int] = {}

    if n_matches_any:
        for idx, ch in enumerate(seq1):
            bit = 1 << idx
            if ch == n_char:
                wildcard_mask |= bit
            else:
                peq[ch] = peq.get(ch, 0) | bit
        if wildcard_mask:
            for ch in peq:
                peq[ch] |= wildcard_mask
    else:
        for idx, ch in enumerate(seq1):
            peq[ch] = peq.get(ch, 0) | (1 << idx)

    pv = all_ones
    mv = 0
    score = m
    high_bit = 1 << (m - 1)

    for ch in seq2:
        eq = all_ones if (n_matches_any and ch == n_char) else peq.get(ch, wildcard_mask)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph = mv | (~(xh | pv) & all_ones)
        mh = pv & xh
        if ph & high_bit:
            score += 1
        elif mh & high_bit:
            score -= 1
        ph = ((ph << 1) | 1) & all_ones
        mh = (mh << 1) & all_ones
        pv = mh | (~(xv | ph) & all_ones)
        mv = ph & xv

    return score


def bounded_edit_distance(
    seq1: str,
    seq2: str,
    max_errors: int,
    n_char: str = "N",
    n_matches_any: bool = True,
) -> int:
    """Return exact Levenshtein distance when ``<= max_errors``, else ``max_errors + 1``.

    Provides zero-allocation $O(1)$ length pruning and $O(L)$ exact solvers for
    ``max_errors`` in ``{0, 1}`` (the barcode and target-index hot path), falling
    back to Myers' bit-parallel word-level DP for ``max_errors >= 2``.

    Args:
        seq1: First sequence.
        seq2: Second sequence.
        max_errors: Error budget threshold (non-negative integer).
        n_char: Wildcard character when ``n_matches_any`` is True.
        n_matches_any: Whether ``n_char`` matches any character at zero cost.

    Returns:
        Exact edit distance ``d`` if ``d <= max_errors``, otherwise ``max_errors + 1``.
    """
    m = len(seq1)
    n = len(seq2)
    diff = m - n if m >= n else n - m
    if diff > max_errors:
        return max_errors + 1

    if seq1 == seq2:
        return 0

    has_wildcard = n_matches_any and (n_char in seq1 or n_char in seq2)

    if max_errors == 0:
        if not has_wildcard:
            return 1
        for c1, c2 in zip(seq1, seq2):
            if c1 != c2 and c1 != n_char and c2 != n_char:
                return 1
        return 0

    if max_errors == 1:
        if m == n:
            mismatches = 0
            if not has_wildcard:
                for c1, c2 in zip(seq1, seq2):
                    if c1 != c2:
                        mismatches += 1
                        if mismatches > 1:
                            return 2
                return mismatches
            for c1, c2 in zip(seq1, seq2):
                if c1 != c2 and c1 != n_char and c2 != n_char:
                    mismatches += 1
                    if mismatches > 1:
                        return 2
            return mismatches

        # |m - n| == 1: d(short, long) <= 1 iff prefix_matches + suffix_matches >= len(short)
        short, long_s = (seq1, seq2) if m < n else (seq2, seq1)
        short_len = len(short)
        if not has_wildcard:
            for idx, ch in enumerate(short):
                if ch != long_s[idx]:
                    return 1 if short[idx:] == long_s[idx + 1 :] else 2
            return 1

        prefix_matches = 0
        while prefix_matches < short_len:
            c1 = short[prefix_matches]
            c2 = long_s[prefix_matches]
            if c1 == c2 or c1 == n_char or c2 == n_char:
                prefix_matches += 1
            else:
                break
        if prefix_matches == short_len:
            return 1

        suffix_matches = 0
        min_needed = short_len - prefix_matches
        while suffix_matches < min_needed:
            s_idx = short_len - 1 - suffix_matches
            c1 = short[s_idx]
            c2 = long_s[s_idx + 1]
            if c1 == c2 or c1 == n_char or c2 == n_char:
                suffix_matches += 1
            else:
                return 2
        return 1

    dist = edit_distance(seq1, seq2, n_char, n_matches_any)
    return dist if dist <= max_errors else max_errors + 1


def make_barcode_rank_plot(barcode_counts: Mapping[str, int]) -> "Figure":
    """Create a barcode-rank plot from full-barcode counts.

    matplotlib is imported here rather than at module scope because it is the single heaviest
    import in the package -- around half a second -- and this is the only function in the
    module that needs it. Everything else here is small pure-sequence arithmetic that the
    matchers and the chemistry definitions depend on, and those sit on the import path of
    every command, including the ones that draw nothing.
    """
    import matplotlib.pyplot as plt

    counts = sorted((count for count in barcode_counts.values() if count > 0), reverse=True)

    fig, ax = plt.subplots(figsize=(10, 6))

    if counts:
        ranks = list(range(1, len(counts) + 1))
        ax.plot(ranks, counts, color="tab:blue")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(left=1)
    else:
        ax.text(
            0.5,
            0.5,
            "No valid barcodes",
            transform=ax.transAxes,
            ha="center",
            va="center",
        )

    ax.grid(True, which="both", ls="-", alpha=0.2)
    ax.set_xlabel("Barcode rank")
    ax.set_ylabel("Reads per barcode")
    ax.set_title("Barcode Rank Plot")
    fig.tight_layout()

    return fig
