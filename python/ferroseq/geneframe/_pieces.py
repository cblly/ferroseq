"""Piece table: an editable sequence that never copies the original chromosome.

An edit splits at most two pieces and adds one, so it costs O(number of pieces) rather than
O(chromosome length). Every base remembers whether it still comes from the original
(reference) buffer, which is how edits are mapped back to reference coordinates.
"""

from __future__ import annotations

from bisect import bisect_right
from itertools import accumulate
from typing import Optional

ORIGINAL, ADDED = 0, 1


class PieceTable:
    __slots__ = ("_orig", "_add", "_pieces", "_starts", "_len")

    def __init__(self, original: bytes) -> None:
        self._orig = original
        self._add = bytearray()
        # each piece: (source, offset into that source's buffer, length)
        self._pieces: list[tuple[int, int, int]] = [(ORIGINAL, 0, len(original))] if original else []
        self._len = len(original)
        self._reindex()

    # ---------------------------------------------------------------- internals
    def _reindex(self) -> None:
        self._starts = [0, *accumulate(p[2] for p in self._pieces)][:-1] if self._pieces else []

    def _buf(self, src: int):
        return self._orig if src == ORIGINAL else self._add

    def _locate(self, pos: int) -> int:
        """Index of the piece containing ``pos`` (requires 0 <= pos < len)."""
        return bisect_right(self._starts, pos) - 1

    def _split(self, pos: int) -> int:
        """Make ``pos`` a piece boundary; return the index of the piece starting there."""
        if pos >= self._len:
            return len(self._pieces)
        i = self._locate(pos)
        start = self._starts[i]
        if start == pos:
            return i
        src, off, length = self._pieces[i]
        cut = pos - start
        self._pieces[i : i + 1] = [(src, off, cut), (src, off + cut, length - cut)]
        self._starts.insert(i + 1, pos)
        return i + 1

    # ---------------------------------------------------------------- public API
    def __len__(self) -> int:
        return self._len

    @property
    def original(self) -> bytes:
        return self._orig

    @property
    def n_pieces(self) -> int:
        return len(self._pieces)

    def slice(self, start: int, end: int) -> bytes:
        if start >= end:
            return b""
        out = []
        i = self._locate(start)
        while i < len(self._pieces) and self._starts[i] < end:
            src, off, length = self._pieces[i]
            p0 = self._starts[i]
            a = max(start, p0) - p0
            b = min(end, p0 + length) - p0
            out.append(self._buf(src)[off + a : off + b])
            i += 1
        return b"".join(out)

    def to_bytes(self) -> bytes:
        if len(self._pieces) == 1 and self._pieces[0][0] == ORIGINAL and self._pieces[0][2] == len(self._orig):
            return self._orig
        return b"".join(self._buf(s)[o : o + n] for s, o, n in self._pieces)

    def replace(self, start: int, end: int, data: bytes) -> bytes:
        """Replace ``[start, end)`` with ``data``; return the bytes that were removed."""
        removed = self.slice(start, end)
        i = self._split(start)
        j = self._split(end)
        new = []
        if data:
            new.append((ADDED, len(self._add), len(data)))
            self._add += data
        self._pieces[i:j] = new
        self._len += len(data) - (end - start)
        self._reindex()
        return removed

    def reference_span(self, start: int, end: int) -> Optional[tuple[int, int]]:
        """Reference coordinates of current ``[start, end)``, or None if any base there was
        added by an earlier edit (or the span crosses a deletion)."""
        if start == end:
            return None if (p := self.reference_point(start)) is None else (p, p)
        if not (0 <= start < end <= self._len):
            return None
        i = self._locate(start)
        ref_start = expect = None
        pos = start
        while pos < end:
            src, off, length = self._pieces[i]
            if src != ORIGINAL:
                return None
            r = off + (pos - self._starts[i])
            if ref_start is None:
                ref_start = r
            elif r != expect:
                return None
            take = min(end, self._starts[i] + length) - pos
            expect = r + take
            pos += take
            i += 1
        return ref_start, expect

    def reference_point(self, pos: int) -> Optional[int]:
        """Reference coordinate of the gap before current position ``pos`` (for insertions)."""
        if pos < self._len:
            i = self._locate(pos)
            src, off, _ = self._pieces[i]
            if src == ORIGINAL:
                return off + (pos - self._starts[i])
        if pos > 0:
            i = self._locate(pos - 1)
            src, off, _ = self._pieces[i]
            if src == ORIGINAL:
                return off + (pos - 1 - self._starts[i]) + 1
        if self._len == 0 and not self._orig:
            return 0
        return None
