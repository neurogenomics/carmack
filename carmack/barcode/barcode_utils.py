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


def edit_distance(seq1, seq2, n_char="N", n_matches_any=True):
    """
    Calculate the Levenshtein (edit) distance between two sequences.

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
    int or float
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
    # Myers' bit-vector recurrence computes the same global unit-cost distance.
    # Equality masks include the declared wildcard in either sequence. Python's
    # arbitrary-width integers avoid a machine-word length limit.
    # https://doi.org/10.1145/316542.316550
    if not seq1:
        return len(seq2)
    if not seq2:
        return len(seq1)
    # Symmetric substitution rule permits the shorter pattern/mask.
    if len(seq1) > len(seq2):
        seq1, seq2 = seq2, seq1
    length = len(seq1)
    all_bits = (1 << length) - 1
    high_bit = 1 << (length - 1)
    masks = {}
    for i, symbol in enumerate(seq1):
        masks[symbol] = masks.get(symbol, 0) | (1 << i)
    wildcard = masks.get(n_char, 0) if n_matches_any else 0
    positive, negative, distance = all_bits, 0, length
    for symbol in seq2:
        equality = (
            all_bits if n_matches_any and symbol == n_char else masks.get(symbol, 0) | wildcard
        )
        vertical = equality | negative
        diagonal = (((equality & positive) + positive) ^ positive) | equality
        horizontal_positive = negative | ~(diagonal | positive)
        horizontal_negative = positive & diagonal
        if horizontal_positive & high_bit:
            distance += 1
        elif horizontal_negative & high_bit:
            distance -= 1
        horizontal_positive = (horizontal_positive << 1) | 1
        positive = ((horizontal_negative << 1) | ~(vertical | horizontal_positive)) & all_bits
        negative = horizontal_positive & vertical
    return distance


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


def edit_distance_at_most_one_exact(a: str, b: str) -> int:
    """Return exact Levenshtein distance clamped at 2 for wildcard-free strings.

    Uses a half-split equivalence: any two strings within one edit (substitution,
    insertion, or deletion) must share either their left half or their right half
    verbatim, letting C-level slice comparisons reject almost all non-matches in
    constant time without a character-by-character DP loop.
    """
    if a == b:
        return 0
    la = len(a)
    lb = len(b)
    if la == lb:
        half = la >> 1
        if a[:half] == b[:half]:
            i = half
            while i < la and a[i] == b[i]:
                i += 1
            return 1 if a[i + 1 :] == b[i + 1 :] else 2
        if a[half:] == b[half:]:
            i = 0
            while i < half and a[i] == b[i]:
                i += 1
            return 1 if a[i + 1 : half] == b[i + 1 : half] else 2
        return 2
    if la == lb + 1:
        half = lb >> 1
        if a[:half] == b[:half]:
            i = half
            while i < lb and a[i] == b[i]:
                i += 1
            return 1 if a[i + 1 :] == b[i:] else 2
        if a[la - (lb - half) :] == b[half:]:
            i = 0
            while i < half and a[i] == b[i]:
                i += 1
            return 1 if a[i + 1 : half + 1] == b[i:half] else 2
        return 2
    if lb == la + 1:
        half = la >> 1
        if a[:half] == b[:half]:
            i = half
            while i < la and a[i] == b[i]:
                i += 1
            return 1 if a[i:] == b[i + 1 :] else 2
        if a[half:] == b[lb - (la - half) :]:
            i = 0
            while i < half and a[i] == b[i]:
                i += 1
            return 1 if a[i:half] == b[i + 1 : half + 1] else 2
        return 2
    return 2


def has_edit1_substring_match(
    text: str,
    left: str,
    right: str,
    left_len: int,
    right_len: int,
) -> bool:
    """Return whether any substring of ``text`` is within 1 edit of ``left + right``.

    Exact semi-global edit-distance ``<= 1`` check for wildcard-free strings where
    ``pattern = left + right``. Any substring within one edit of ``pattern`` must
    contain either ``left`` verbatim at its start or ``right`` verbatim at its end,
    so locating exact occurrences with ``str.find`` and verifying the complementary
    half with :func:`edit_distance_at_most_one_exact` is equivalent to a full
    semi-global Myers scan.
    """
    text_len = len(text)
    if text_len < left_len + right_len - 1:
        return False

    pos = text.find(left)
    while pos != -1:
        right_start = pos + left_len
        if right_start + right_len - 1 <= text_len:
            if (
                right_start + right_len <= text_len
                and edit_distance_at_most_one_exact(
                    text[right_start : right_start + right_len], right
                )
                <= 1
            ):
                return True
            if (
                edit_distance_at_most_one_exact(
                    text[right_start : right_start + right_len - 1], right
                )
                <= 1
            ):
                return True
            if (
                right_start + right_len + 1 <= text_len
                and edit_distance_at_most_one_exact(
                    text[right_start : right_start + right_len + 1], right
                )
                <= 1
            ):
                return True
        pos = text.find(left, pos + 1)

    pos = text.find(right)
    while pos != -1:
        if pos >= left_len - 1:
            if (
                pos >= left_len
                and edit_distance_at_most_one_exact(text[pos - left_len : pos], left) <= 1
            ):
                return True
            if edit_distance_at_most_one_exact(text[pos - left_len + 1 : pos], left) <= 1:
                return True
            if (
                pos >= left_len + 1
                and edit_distance_at_most_one_exact(text[pos - left_len - 1 : pos], left) <= 1
            ):
                return True
        pos = text.find(right, pos + 1)

    return False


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
