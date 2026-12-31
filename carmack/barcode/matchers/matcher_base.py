from abc import ABC, abstractmethod
from functools import lru_cache
from typing import ClassVar, Literal

from carmack.barcode.barcode_utils import edit_distance, edit_distance_at_most_one_exact
from carmack.barcode.extraction_dataclasses import BarcodeMatchAttempt
from carmack.chemistry.chemistry_base import ChemistryBase
from carmack.chemistry.read_component import ReadComponent, ReadComponentType


@lru_cache(maxsize=4096)
def _entry_edit1_halves(entry: str) -> tuple[str, str, int, int, bool]:
    """Precompute left/right halves and wildcard-free status for exact edit-1 checks."""
    length = len(entry)
    half = length >> 1
    return entry[:half], entry[half:], half, length - half, ("N" not in entry)


@lru_cache(maxsize=4096)
def _entry_myers_profile(entry: str) -> tuple[dict[str, int], int, int, int]:
    """Precompute character bitmasks and bounds for Myers DP over a whitelist entry."""
    length = len(entry)
    masks: dict[str, int] = {}
    for idx, symbol in enumerate(entry):
        masks[symbol] = masks.get(symbol, 0) | (1 << idx)
    wildcard = masks.get("N", 0)
    if wildcard:
        masks = {symbol: bits | wildcard for symbol, bits in masks.items()}
    all_bits = (1 << length) - 1
    high_bit = 1 << (length - 1) if length else 0
    return masks, wildcard, all_bits, high_bit


def best_window(
    read: str, entry: str, expected_start: int, max_errors: int, lower_bound: int = 0
) -> tuple[bool, int, int, int]:
    """
    Find the window of ``read`` that best represents ``entry`` near ``expected_start``.

    Both searching matchers locate a whitelist entry approximately -- one by a seed k-mer, the
    other by a local alignment -- and then have to report the entry's *extent* in the read.
    They share this function so they cannot disagree about that extent, because everything
    measured off a component's edge is measured off whatever they report: the adjacent spacer
    evidence the ambiguity tie-break depends on, and the UMI start, which is taken off the
    preceding barcode's span end.

    Windows are enumerated over the small band the error budget permits and ranked lowest-first
    on ``(edit distance, deviation of the window length from the entry's, distance of the
    window start from expected_start)``. The second and third terms are the point. A window one
    base short of the entry is inside the budget and reaches the *same* edit distance as the
    full-length window when the error sits at the entry's last base, so reporting the first
    window that reaches the minimum returns a 9bp span for a 10bp barcode -- which moves the
    component's 3' boundary, sends the spacer check a base off, and costs the true candidate a
    tie-break it should have won.

    Args:
        read: The sequencing read to take windows from.
        entry: The whitelist entry being measured, whose length sets the target window length.
        expected_start: Where in ``read`` the entry is thought to begin. Windows are searched
            within ``max_errors`` of it, since that is as far as the budget lets the true start
            drift from an approximate location.
        max_errors: Maximum edit distance allowed between a window and ``entry``.
        lower_bound: Earliest position in ``read`` a window may begin at. Defaults to 0, which
            bounds nothing. A caller that has already restricted where a match may begin
            passes that restriction here, so recovering a clipped base cannot quietly reach
            back past it.

    Returns:
        ``(is_valid, start, end, edit_distance)``. ``is_valid`` is False, with a span of
        ``(-1, -1)``, when no window in the band is within the budget; ``edit_distance`` is
        then the closest distance reached, for logging.
    """
    entry_len = len(entry)
    read_len = len(read)

    # Search within a small band around the expected start
    min_start = max(0, lower_bound, expected_start - max_errors)
    max_start = min(read_len - 1, expected_start + max_errors)

    # Only consider window sizes where |win_len - entry_len| <= max_errors
    # This is the key pruning: window length alone must allow <= max_errors
    min_len = max(1, entry_len - max_errors)
    max_len = min(read_len, entry_len + max_errors)

    if min_start > max_start or read_len - min_start < min_len:
        return (False, -1, -1, max_errors + 1)

    # Exact half-split fast path for max_errors == 1 without N wildcards: any window within
    # 1 edit of entry must match either its left half at the start or its right half at the
    # end, replacing per-character Myers bit-vector loops with C-level slice checks.
    if max_errors == 1 and entry_len >= 4:
        left, right, left_len, right_len, pure_entry = _entry_edit1_halves(entry)
        if pure_entry:
            max_end = min(read_len, max_start + max_len)
            band = read[min_start:max_end]
            if "N" not in band:
                # Exact match returns the earliest valid start, matching the Myers loop order.
                pos = band.find(entry)
                if pos != -1 and pos <= max_start - min_start:
                    start = min_start + pos
                    return (True, start, start + entry_len, 0)
                has_left = left in band
                has_right = right in band
                if not has_left and not has_right:
                    return (False, -1, -1, 2)
                best_dev = 2
                best_sdist = 2
                best_start = -1
                best_end = -1
                for start in range(min_start, max_start + 1):
                    rem = read_len - start
                    if rem < min_len:
                        break
                    hi_len = max_len if rem >= max_len else rem
                    left_matched = has_left and read[start : start + left_len] == left
                    for win_len in range(min_len, hi_len + 1):
                        end = start + win_len
                        if left_matched:
                            dist = edit_distance_at_most_one_exact(
                                read[start + left_len : end], right
                            )
                        elif has_right and read[end - right_len : end] == right:
                            dist = edit_distance_at_most_one_exact(
                                read[start : end - right_len], left
                            )
                        else:
                            continue
                        if dist > 1:
                            continue
                        dev = win_len - entry_len
                        if dev < 0:
                            dev = -dev
                        sdist = start - expected_start
                        if sdist < 0:
                            sdist = -sdist
                        if dev < best_dev or (dev == best_dev and sdist < best_sdist):
                            best_dev = dev
                            best_sdist = sdist
                            best_start = start
                            best_end = end
                if best_start != -1:
                    return (True, best_start, best_end, 1)
                return (False, -1, -1, 2)

    if entry_len == 0:
        best_dist = max_errors + 1
        best_rank_empty: tuple[int, int, int] | None = None
        best_span_empty = (-1, -1)
        for start in range(min_start, max_start + 1):
            max_len_at_start = min(max_len, read_len - start)
            if max_len_at_start < min_len:
                continue
            for win_len in range(min_len, max_len_at_start + 1):
                dist = edit_distance(read[start : start + win_len], entry, "N", True)
                best_dist = min(best_dist, dist)
                if dist > max_errors:
                    continue
                if dist == 0:
                    return (True, start, start + win_len, 0)
                rank = (dist, abs(win_len - entry_len), abs(start - expected_start))
                if best_rank_empty is None or rank < best_rank_empty:
                    best_rank_empty = rank
                    best_span_empty = (start, start + win_len)
        if best_rank_empty is not None:
            return (True, best_span_empty[0], best_span_empty[1], best_rank_empty[0])
        return (False, -1, -1, best_dist)

    masks, wildcard, all_bits, high_bit = _entry_myers_profile(entry)
    masks_get = masks.get

    # Every feasible window is a substring of read[min_start : min(read_len, max_start + max_len)].
    # A single wildcard-aware semi-global Myers sweep rejects bands containing no substring
    # within max_errors without enumerating individual starts; when no window is within budget,
    # the closest reported distance is clamped at max_errors + 1.
    if entry_len > max_errors:
        band = read[min_start : min(read_len, max_start + max_len)]
        pv = all_bits
        mv = 0
        score = entry_len
        found = False
        if "N" in band:
            for ch in band:
                eq = all_bits if ch == "N" else masks_get(ch, wildcard)
                xv = eq | mv
                xh = (((eq & pv) + pv) ^ pv) | eq
                ph = mv | (~(xh | pv) & all_bits)
                mh = pv & xh
                if ph & high_bit:
                    score += 1
                elif mh & high_bit:
                    score -= 1
                    if score <= max_errors:
                        found = True
                        break
                ph = (ph << 1) & all_bits
                mh = (mh << 1) & all_bits
                pv = mh | (~(xv | ph) & all_bits)
                mv = ph & xv
        else:
            for ch in band:
                eq = masks_get(ch, wildcard)
                xv = eq | mv
                xh = (((eq & pv) + pv) ^ pv) | eq
                ph = mv | (~(xh | pv) & all_bits)
                mh = pv & xh
                if ph & high_bit:
                    score += 1
                elif mh & high_bit:
                    score -= 1
                    if score <= max_errors:
                        found = True
                        break
                ph = (ph << 1) & all_bits
                mh = (mh << 1) & all_bits
                pv = mh | (~(xv | ph) & all_bits)
                mv = ph & xv
        if not found:
            return (False, -1, -1, max_errors + 1)

    # Rank of the best window so far, lowest wins. None until a window inside the budget is seen.
    best_rank: tuple[int, int, int] | None = None
    best_span = (-1, -1)

    # One global Myers sweep per start yields exact distances for every window length in
    # ascending order, matching independent per-window DP calls with identical tie-breaking.
    for start in range(min_start, max_start + 1):
        max_len_at_start = min(max_len, read_len - start)
        if max_len_at_start < min_len:
            continue

        pv = all_bits
        mv = 0
        dist = entry_len
        segment = read[start : start + max_len_at_start]
        seg_has_n = "N" in segment
        start_dev = abs(start - expected_start)

        for idx, ch in enumerate(segment):
            eq = all_bits if (seg_has_n and ch == "N") else masks_get(ch, wildcard)
            xv = eq | mv
            xh = (((eq & pv) + pv) ^ pv) | eq
            ph = mv | ~(xh | pv)
            mh = pv & xh
            if ph & high_bit:
                dist += 1
            elif mh & high_bit:
                dist -= 1
            ph = (ph << 1) | 1
            pv = ((mh << 1) | ~(xv | ph)) & all_bits
            mv = ph & xv

            win_len = idx + 1
            if win_len >= min_len and dist <= max_errors:
                # Early exit: a zero-distance window cannot be improved on. Its length already
                # equals the entry's, since any length difference costs at least one edit.
                if dist == 0:
                    return (True, start, start + win_len, 0)

                rank = (dist, abs(win_len - entry_len), start_dev)
                if best_rank is None or rank < best_rank:
                    best_rank = rank
                    best_span = (start, start + win_len)

    if best_rank is not None:
        return (True, best_span[0], best_span[1], best_rank[0])

    return (False, -1, -1, max_errors + 1)


class UnresolvedComponentStartError(ValueError):
    """
    Raised when an operation needs a fixed start position the component does not have.

    ``ReadStructure.compute_start_positions`` can only resolve offsets while every preceding
    component has a known length. Once a variable-length component is reached, ``start`` is left
    as ``None`` for that component and for every component following it. A matcher may therefore
    hold a component with no fixed start, so helpers that assume one must say so explicitly
    rather than fail on arithmetic against ``None``.

    Subclasses ``ValueError`` because an unresolved start is a bad-value condition, which also
    keeps any existing broad ``except ValueError`` handling working unchanged.
    """


class MatcherBase(ABC):
    """
    Abstract base class for barcode matchers.

    Subclasses must implement the match method to perform barcode matching
    based on the provided whitelist and read structure.

    Attributes:
        allowed_component_types: The component types this matcher can structurally handle.
            It is a class attribute rather than a constructor argument deliberately, so that a
            caller cannot widen it by accident; a subclass that can genuinely handle another
            component type overrides it.
    """

    allowed_component_types: ClassVar[frozenset[ReadComponentType]] = frozenset(
        {ReadComponentType.BARCODE}
    )

    def __init__(
        self,
        whitelist: tuple[str, ...],
        component: ReadComponent,
        chemistry: ChemistryBase,
    ):
        self.whitelist_set = frozenset(whitelist)
        self.component = component
        self.chemistry = chemistry

        # Check the component is a type this matcher class declares it can handle
        allowed = type(self).allowed_component_types
        if self.component.type not in allowed:
            permitted = ", ".join(sorted(allowed))
            raise ValueError(
                f"{type(self).__name__} cannot handle component {self.component} of type "
                f"{self.component.type}; permitted component types: {permitted}"
            )

    @abstractmethod
    def match(self, read: str, start_idx: int = 0) -> list[BarcodeMatchAttempt]:
        """
        Attempt to match barcodes in the given read.

        Args:
            read: The sequencing read to match against.
            start_idx: Bounds where in the read this matcher looks, as a hint from the caller that
                everything before it has already been consumed. *What* it bounds is
                matcher-specific and is documented on each implementation: for some it is a hard
                floor on where a match may begin, for others only a floor on where the search is
                seeded, in which case a returned match is **not** guaranteed to begin at or after
                it. Defaults to 0, which imposes no bound.

        Returns:
            List of BarcodeMatchAttempt objects representing the match results. Ambiguity can be
            represented by multiple attempts with the same candidate but different matches. Every
            ``read_idx`` is in original-read coordinates regardless of ``start_idx``, so a caller
            never has to add the offset back.

        Note:
            The two searching matchers enforce ``start_idx`` differently and are deliberately not
            unified: ``KmerMatcher`` treats it as a floor on seeding only, while
            ``AlignmentMatcher`` trims the read to it and so treats it as a floor on the match
            itself. Changing either would move existing barcode calls, so the divergence is
            recorded here rather than reconciled.
        """
        pass

    # Helper funcs
    def check_read_len(self, read: str) -> bool:
        """
        Check if the read is long enough to contain the component.

        Requires a resolved start position, since the component's extent in the read is its
        start plus its length.

        Args:
            read: The sequencing read to measure.

        Returns:
            True if the read extends to the end of the component, False otherwise.

        Raises:
            UnresolvedComponentStartError: If the component has no resolved start position.
        """
        if self.component.start is None:
            raise UnresolvedComponentStartError(
                f"Component {self.component.name} has no resolved start position, so its extent "
                "in the read cannot be computed. A component without a resolved start must be "
                "located by a matcher that does not rely on a fixed start."
            )
        end = self.component.start + self.component.length
        return len(read) >= end

    def component_window(self, read: str, max_errors: int) -> tuple[int, int]:
        """
        Return the half-open region of ``read`` this component may be located in.

        A component is bounded to its own extent widened, either side, by everything that can
        have moved it: the drift its chemistry's layout permits, plus the error budget the
        caller is searching with. Drift accounts for the read the matcher is handed being
        displaced -- an indel in any component ahead of this one shifts it -- and the budget
        accounts for the match itself being allowed to start a base or two out. Nothing else
        can put the component anywhere, so nothing else belongs in the bound.

        Bounding by the gap to the neighbouring barcode instead, as this once did, measured
        the wrong thing everywhere rather than only where it ran out of read. The distance to
        the next barcode is the width of the primer between them; it says how much room a
        component *could* occupy without colliding with its neighbour, not how far anything
        can have pushed it. It was far too generous in both directions: a two-sided window
        admitted a valid whitelist entry planted twenty bases from where its component belongs
        just as readily as the unbounded side did. And ``get_next(..., bc_only=True)`` is
        ``None`` for the last barcode of every shipped chemistry, so that side fell through to
        ``len(read)`` and the last barcode was searched across the UMI, the poly-G anchor, the
        target index, the Mosaic End and the whole cDNA insert -- a stretch in which a 96-entry
        10bp whitelist finds a chance exact match often enough to fabricate cell barcodes, and
        an exact chance match beats the component's own error-bearing window outright, so no
        tie is formed and no tie-break or spacer check is ever reached.

        The component's own length is added on the high side because the window bounds a
        *span*, not a start. A component drifted the full tolerance begins at the ceiling the
        tolerance sets and still occupies its own length behind that, so a ceiling without the
        length would cut the very read the tolerance was computed to admit.

        Args:
            read: The sequencing read being searched, used only for its length.
            max_errors: The error budget the caller matches this component with.

        Returns:
            ``(low, high)``, a half-open slice of ``read``, clamped to it. Spans the whole read
            when the layout makes no positional prediction for this component, since there is
            then nothing to measure a displacement from -- a target index, for instance, is
            located by the anchor run in front of it rather than by an offset, and that anchor
            has already bounded it before a matcher sees it.
        """
        expected_start = self.component.start
        drift = self.chemistry.drift_tolerance(self.component)
        # Having no resolved start and having no drift prediction are one fact with two
        # symptoms: both fall out of the same walk stopping at the first variable-length
        # component. Tested together so a type checker sees both narrowed at once.
        if expected_start is None or drift is None:
            return (0, len(read))

        tolerance = drift + max_errors
        low = expected_start - tolerance
        high = expected_start + self.component.length + tolerance

        return (max(0, min(low, len(read))), max(0, min(high, len(read))))

    def requires_spacer_evidence(self, read_idx: tuple[int, int], max_errors: int) -> bool:
        """
        Whether a candidate that arrived alone has to be corroborated by an adjacent spacer.

        Arriving alone is not itself evidence, so a lone candidate is not simply waved
        through. But what a lone candidate still owes depends on how well it already agrees
        with the read structure, and two different things can leave it the only one standing.

        A candidate sitting where the layout can account for it is already corroborated by its
        position, which is the prediction the read structure makes. Demanding a spacer as well
        would throw reads away for a reason unrelated to their barcode: an adjacent primer is
        22bp and has to match exactly, so a single error anywhere in it removes the evidence,
        and reads reaching a searching matcher at all are the error-laden ones.

        A candidate found beyond that is a different claim -- that the component is somewhere
        the structure cannot put it -- and needs something beyond itself to support it.
        Requiring a flanking spacer there is what closes the path that assigned a barcode read
        off a neighbouring component's sequence or off the insert.

        The threshold is the larger of the drift the layout permits and the budget the
        component is matched with, never their sum. Keyed on the sum it would be vacuous:
        ``component_window`` admits a full-length span at exactly that displacement and
        nothing past it, so the rule could never fire on a full-length candidate. Keyed on the
        drift alone it would be tighter than the budget wherever the layout permits no drift
        at all, which would refuse a first barcode found one base out with no upstream
        component able to have moved it. The larger of the two is never tighter than either,
        and it leaves a real band -- displacement in ``(drift, drift + max_errors]`` -- where
        the window admits a candidate and this rule still refuses it.

        A component the layout cannot place at all is exempt: where the structure predicts no
        position, position neither corroborates nor contradicts, so there is nothing for a
        displacement rule to measure. The exemption is load-bearing rather than merely tidy.
        A target index sits behind a homopolymer and in front of a Mosaic End shipped with
        ``verify`` false, so its spacer check returns nothing on every read by construction;
        demanding evidence would be unanswerable, and every read would be reported as carrying
        no target at all. Such a component is bounded before it reaches a matcher, by the
        anchor run that locates it, and that bound is its corroboration.

        Args:
            read_idx: The candidate's span, in original-read coordinates.
            max_errors: The error budget this candidate was matched with. Passed in rather
                than read off the matcher because this class owns no budget, one subclass has
                none at all, and a caller matching a target index passes that component's
                budget rather than a barcode's.

        Returns:
            True when the candidate must carry at least one adjacent spacer to be assigned.
        """
        drift = self.chemistry.drift_tolerance(self.component)
        expected_start = self.component.start
        # Both halves of the same fact again, so the second can only be reached with the
        # first. Named alongside it so the comparison below is narrowed to two integers
        # rather than measured against a possible None.
        if drift is None or expected_start is None:
            return False

        return abs(read_idx[0] - expected_start) > max(drift, max_errors)

    def check_spacers(
        self, read: str, match_idx: tuple[int, int]
    ) -> dict[Literal["upstream", "downstream"], str | None]:
        """Check if appropriate spacer sequence(s) are present adjacent to the barcode match."""

        # Get adjacent spacer regions based on read structure
        spacer_components: dict[Literal["upstream", "downstream"], ReadComponent | None] = {
            "upstream": self.chemistry.read_structure.get_previous(self.component),
            "downstream": self.chemistry.read_structure.get_next(self.component),
        }

        def match_seq(
            loc: Literal["upstream", "downstream"], spacer_component: ReadComponent | None
        ) -> str | None:
            if (
                spacer_component
                and spacer_component.type in (ReadComponentType.PRIMER, ReadComponentType.OTHER)
                and spacer_component.sequence
                and spacer_component.verify
            ):
                spacer_seq = None
                if loc == "upstream":
                    if match_idx[0] >= spacer_component.length:
                        spacer_seq = read[match_idx[0] - spacer_component.length : match_idx[0]]
                elif loc == "downstream":
                    if len(read) - match_idx[1] >= spacer_component.length:
                        spacer_seq = read[match_idx[1] : match_idx[1] + spacer_component.length]

                if spacer_seq is not None and spacer_seq == spacer_component.sequence:
                    return (
                        spacer_component.name
                    )  # Return spacer name if present and matches expected sequence

            return None  # No defined spacer sequence, treat as not present

        is_present = {}
        for loc, spacer_comp in spacer_components.items():
            is_present[loc] = match_seq(loc, spacer_comp)

        return is_present
