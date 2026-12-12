"""Length-aware directional Levenshtein UMI deduplication for raw variable-length UMIs.

Early-UMI libraries synthesized prior to IVT (e.g. ``SK727`` 12-nt UMIs carrying 10..13 nt
oligo synthesis indels) emit raw unpadded UMI sequences so distinct lengths never collide
under fixed-width padding or truncation. Because ``umi_tools 1.1.6`` assumes equal-length
UMI strings at each coordinate (raising ``AttributeError`` under NumPy 2.x when its Cython
``edit_distance`` returns ``np.Inf`` on mixed lengths), this module provides native
length-aware directional UMI clustering over arbitrary UMI lengths using ``carmack``'s
exact bounded Levenshtein distance (substitutions and indels).
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Mapping
from dataclasses import dataclass

from carmack.barcode.barcode_utils import bounded_edit_distance


@dataclass(frozen=True)
class UmiCluster:
    """One deduplicated UMI molecule family rooted at its highest-count representative."""

    representative: str
    total_reads: int
    member_counts: dict[str, int]


def cluster_variable_length_umis(
    umi_observations: Mapping[str, int] | Iterable[str],
    *,
    max_edits: int = 1,
    directional_ratio: int = 2,
) -> list[UmiCluster]:
    """Cluster raw variable-length UMIs at one genomic locus via directional Levenshtein adjacency.

    Mirrors the ``umi_tools directional`` network rule generalized to true edit distance
    (substitutions + 1-bp indels) across mixed UMI lengths without fixed-width padding or
    truncation: a directed edge ``u -> v`` exists when ``edit_distance(u, v) <= max_edits``
    and ``count(u) >= directional_ratio * count(v) - 1``. Connected components rooted at
    unvisited highest-count nodes form distinct molecule families.

    Args:
        umi_observations: Either a ``{raw_umi: read_count}`` mapping or an iterable of raw
            UMI strings observed at the same ``(cell_barcode, chrom, strand, cut_pos)`` locus.
        max_edits: Maximum Levenshtein distance (substitutions + indels) linking parent and
            child UMI tags. Set ``0`` for exact raw-sequence deduplication.
        directional_ratio: Parent-to-child count ratio threshold (default ``2``, matching
            ``count_u >= 2 * count_v - 1``).

    Returns:
        Deterministic list of :class:`UmiCluster` families ordered by descending ``total_reads``,
        then ``(-len(representative), representative)``.
    """
    if max_edits < 0:
        raise ValueError(f"max_edits must be >= 0, got {max_edits}")
    if directional_ratio < 1:
        raise ValueError(f"directional_ratio must be >= 1, got {directional_ratio}")

    counts: Counter[str] = Counter()
    if isinstance(umi_observations, Mapping):
        for raw_umi, cnt in umi_observations.items():
            c_int = int(cnt)
            if c_int < 0:
                raise ValueError(f"Negative UMI count for '{raw_umi}': {c_int}")
            if c_int > 0:
                counts[str(raw_umi).upper()] += c_int
    else:
        for raw_umi in umi_observations:
            s = str(raw_umi).upper()
            if s:
                counts[s] += 1

    if not counts:
        return []

    ordered = sorted(counts.keys(), key=lambda u: (-counts[u], -len(u), u))
    if max_edits == 0:
        return [
            UmiCluster(representative=u, total_reads=counts[u], member_counts={u: counts[u]})
            for u in ordered
        ]

    adjacency: dict[str, list[str]] = {u: [] for u in ordered}
    n_unique = len(ordered)
    for i in range(n_unique):
        u = ordered[i]
        cu = counts[u]
        lu = len(u)
        for j in range(i + 1, n_unique):
            v = ordered[j]
            if abs(lu - len(v)) > max_edits:
                continue
            cv = counts[v]
            if cu < directional_ratio * cv - 1:
                continue
            dist = bounded_edit_distance(u, v, max_edits, "N", False)
            if dist <= max_edits:
                adjacency[u].append(v)

    visited: set[str] = set()
    clusters: list[UmiCluster] = []
    for root in ordered:
        if root in visited:
            continue
        stack = [root]
        visited.add(root)
        members: dict[str, int] = {}
        while stack:
            cur = stack.pop()
            members[cur] = counts[cur]
            for child in adjacency[cur]:
                if child not in visited:
                    visited.add(child)
                    stack.append(child)
        clusters.append(
            UmiCluster(
                representative=root,
                total_reads=sum(members.values()),
                member_counts=dict(sorted(members.items(), key=lambda kv: (-kv[1], kv[0]))),
            )
        )

    clusters.sort(
        key=lambda cl: (-cl.total_reads, -len(cl.representative), cl.representative)
    )
    return clusters
