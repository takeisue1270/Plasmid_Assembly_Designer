"""Read, check and rebuild the restriction-site block of a SnapGene ``.dna``.

Block 3 is not a cache SnapGene refreshes on open -- it *is* the enzyme list
the map shows, together with every site.  Remove it and SnapGene shows no
enzymes at all; copy it unchanged from a backbone into a derivative and the
derivative shows the backbone's sites, not its own.

Layout (unsigned integers, mixed endianness as noted)::

    1 byte      flag, always 1
    4 bytes BE  byte length of the pattern list
    ...         the enzyme set: recognition patterns, comma separated, one
                entry per strand, so a non-palindromic enzyme appears twice
    4 bytes BE  x N   number of sites, one per pattern
    2 bytes BE  x N   the same counts again
    4 bytes BE  x 7   group offsets (see below)
    2 bytes LE  x S   every site position, 0-based, grouped by pattern and
                      ascending within a pattern.  S is the sum of the counts

A count is the number of plain forward-strand matches of that pattern,
wrapping the origin when the map is circular.

The seven offsets point into a buffer SnapGene builds in memory.  Only their
shape is recoverable from the file: the pattern list is split into six groups
at fixed indices, and ``offset[j] = offset[0] + 2 * (sites before group j)``,
so ``offset[6] - offset[0]`` is twice the total number of sites.  ``offset[0]``
is ``slope * len(sequence) + intercept``, with a slope and an intercept that
belong to the enzyme set.  Those unknowns -- the boundaries, the slope and the
intercept -- are fitted from maps SnapGene itself wrote that use the same
enzyme set, and the fit must reproduce every one of them before it is used.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import struct
import sys
import time
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import config as _config  # noqa: E402

ENZYME_BLOCK = 3
SEQUENCE_BLOCK = 0
OFFSET_COUNT = 7

# What each IUPAC code can stand for.
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "GC", "W": "AT",
    "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
    "H": "ACT", "V": "ACG", "N": "ACGT",
}

# A sequence base counts as a site only when it is *certainly* the enzyme's
# base -- its set of possibilities must be contained in what the pattern
# allows. A plasmid whose sequence carries an ambiguity code therefore still
# cuts where the ambiguity cannot make it anything else: a CC[R]G in the map is
# counted by SnapGene as a CCDG site, because R is A or G and both are in D.
# A code that merely overlaps does not count.
MATCHES = {
    code: "[{}]".format("".join(sorted(c for c, bases in IUPAC.items()
                                       if set(bases) <= set(allowed))))
    for code, allowed in IUPAC.items()
}

_df = None
_compiled: dict[str, re.Pattern] = {}


class EnzymeBlockError(ValueError):
    pass


def df(cfg=None):
    global _df
    if _df is None:
        sys.path.insert(0, str((cfg or _config.load()).registrar))
        from snapgene_primers import dna_format

        _df = dna_format
    return _df


def _rx(pattern: str) -> re.Pattern:
    if pattern not in _compiled:
        try:
            _compiled[pattern] = re.compile(
                "(?={})".format("".join(MATCHES[c] for c in pattern))
            )
        except KeyError as exc:
            raise EnzymeBlockError(
                f"pattern {pattern!r} has a non-IUPAC code {exc}") from exc
    return _compiled[pattern]


@dataclass
class EnzymeBlock:
    flag: int
    patterns: list[str]
    counts: list[int]
    offsets: list[int]
    positions: list[list[int]]

    def set_id(self) -> str:
        return hashlib.md5(",".join(self.patterns).encode()).hexdigest()[:12]

    def total(self) -> int:
        return sum(self.counts)


def decode(payload: bytes) -> EnzymeBlock:
    if len(payload) < 5:
        raise EnzymeBlockError("enzyme block is too short")
    flag = payload[0]
    (length,) = struct.unpack_from(">I", payload, 1)
    patterns = payload[5 : 5 + length].decode("ascii").split(",")
    n = len(patterns)
    base = 5 + length
    counts = list(struct.unpack_from(f">{n}I", payload, base))
    counts16 = list(struct.unpack_from(f">{n}H", payload, base + 4 * n))
    if counts16 != counts:
        raise EnzymeBlockError("the 16-bit and 32-bit count tables disagree")
    offsets = list(struct.unpack_from(f">{OFFSET_COUNT}I", payload, base + 6 * n))
    start = base + 6 * n + 4 * OFFSET_COUNT
    total = sum(counts)
    if len(payload) - start != 2 * total:
        raise EnzymeBlockError(
            f"position table is {len(payload) - start} bytes, expected {2 * total}"
        )
    flat = struct.unpack_from(f"<{total}H", payload, start)
    positions, k = [], 0
    for count in counts:
        positions.append(list(flat[k : k + count]))
        k += count
    return EnzymeBlock(flag, patterns, counts, offsets, positions)


def encode(block: EnzymeBlock) -> bytes:
    text = ",".join(block.patterns).encode("ascii")
    n = len(block.patterns)
    out = bytearray([block.flag])
    out += struct.pack(">I", len(text))
    out += text
    out += struct.pack(f">{n}I", *block.counts)
    out += struct.pack(f">{n}H", *block.counts)
    out += struct.pack(f">{OFFSET_COUNT}I", *block.offsets)
    flat = [p for group in block.positions for p in group]
    out += struct.pack(f"<{len(flat)}H", *flat)
    return bytes(out)


def find_sites(sequence: str, circular: bool, pattern: str) -> list[int]:
    """0-based forward-strand matches, wrapping the origin on a circular map."""
    search = sequence + sequence[: len(pattern) - 1] if circular else sequence
    return [
        m.start() for m in _rx(pattern).finditer(search) if m.start() < len(sequence)
    ]


def recompute(sequence: str, circular: bool, patterns: list[str]) -> list[list[int]]:
    sequence = sequence.upper()
    return [find_sites(sequence, circular, p) for p in patterns]


@dataclass
class OffsetLaw:
    """How ``offsets`` is derived, for one enzyme set."""

    boundaries: list[int]
    slope: int
    intercept: int

    def build(self, sequence_length: int, counts: list[int]) -> list[int]:
        cumulative = [0]
        for count in counts:
            cumulative.append(cumulative[-1] + count)
        base = self.slope * sequence_length + self.intercept
        return [base + 2 * cumulative[b] for b in self.boundaries]


def fit_law(samples: list[tuple[int, EnzymeBlock]]) -> OffsetLaw:
    """Fit the offset law from maps SnapGene wrote, and check it on all of them."""
    if len(samples) < 2:
        raise EnzymeBlockError("need at least two reference maps to fit the offset law")

    candidates = None
    for _length, block in samples:
        cumulative = [0]
        for count in block.counts:
            cumulative.append(cumulative[-1] + count)
        here = []
        for offset in block.offsets:
            want = offset - block.offsets[0]
            if want % 2:
                raise EnzymeBlockError("an offset difference is not a whole site count")
            here.append({i for i, v in enumerate(cumulative) if v == want // 2})
        candidates = (
            here if candidates is None
            else [a & b for a, b in zip(candidates, here, strict=True)]
        )
    if any(not s for s in candidates):
        raise EnzymeBlockError("group boundaries are not consistent across the maps")
    boundaries = [min(s) for s in candidates]

    by_length = {length: block.offsets[0] for length, block in samples}
    lengths = sorted(by_length)
    if len(lengths) < 2:
        raise EnzymeBlockError("reference maps must differ in length")
    span = lengths[-1] - lengths[0]
    rise = by_length[lengths[-1]] - by_length[lengths[0]]
    if rise % span:
        raise EnzymeBlockError("the offset base is not linear in the sequence length")
    slope = rise // span
    intercept = by_length[lengths[0]] - slope * lengths[0]

    law = OffsetLaw(boundaries, slope, intercept)
    for length, block in samples:
        if law.build(length, block.counts) != block.offsets:
            raise EnzymeBlockError("the fitted law does not reproduce every reference map")
    return law


def rebuild(
    block: EnzymeBlock, sequence: str, circular: bool, law: OffsetLaw
) -> EnzymeBlock:
    positions = recompute(sequence, circular, block.patterns)
    counts = [len(p) for p in positions]
    return EnzymeBlock(
        flag=block.flag,
        patterns=list(block.patterns),
        counts=counts,
        offsets=law.build(len(sequence), counts),
        positions=positions,
    )


# ---------------------------------------------------------------- file level


@dataclass
class MapFile:
    path: Path
    sequence: str
    circular: bool
    block: EnzymeBlock | None

    def consistent(self) -> bool:
        if self.block is None:
            return False
        return self.block.positions == recompute(
            self.sequence, self.circular, self.block.patterns
        )


def read_map(path: Path, cfg=None) -> MapFile:
    df_ = df(cfg)
    blocks = df_.parse_blocks(path.read_bytes())
    info = df_.read_sequence_block(df_.find_block(blocks, SEQUENCE_BLOCK))
    raw = df_.find_block(blocks, ENZYME_BLOCK)
    return MapFile(
        path=path,
        sequence=info.sequence.upper(),
        circular=info.circular,
        block=decode(raw.payload) if raw is not None else None,
    )


def write_block(
    path: Path, block: EnzymeBlock, backup_dir: Path | None, stamp: str, cfg=None
) -> None:
    df_ = df(cfg)
    data = path.read_bytes()
    blocks = df_.parse_blocks(data)
    payload = encode(block)
    for i, b in enumerate(blocks):
        if b.type_id == ENZYME_BLOCK:
            blocks[i] = df_.Block(ENZYME_BLOCK, payload)
            break
    else:
        at = next((i for i, b in enumerate(blocks) if b.type_id == SEQUENCE_BLOCK), 0) + 1
        blocks.insert(at, df_.Block(ENZYME_BLOCK, payload))
    if backup_dir is not None:
        backup_dir.mkdir(parents=True, exist_ok=True)
        (backup_dir / f"{path.stem}.bak_{stamp}{path.suffix}").write_bytes(data)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_bytes(df_.serialize_blocks(blocks))
    temporary.replace(path)


def laws_from(maps: list[MapFile]) -> dict[str, OffsetLaw]:
    """Fit one offset law per enzyme set, using only self-consistent maps."""
    groups: dict[str, list[tuple[int, EnzymeBlock]]] = {}
    for m in maps:
        if m.block is not None and m.consistent():
            groups.setdefault(m.block.set_id(), []).append((len(m.sequence), m.block))
    laws = {}
    for set_id, samples in groups.items():
        try:
            laws[set_id] = fit_law(samples)
        except EnzymeBlockError as error:
            print(f"[warn] enzyme set {set_id}: {error}")
    return laws


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--file", action="append", type=Path, default=[])
    parser.add_argument("--plasmid-dir", type=Path)
    parser.add_argument("--match", help="only files whose name matches this regex")
    parser.add_argument("--apply", action="store_true", help="rewrite the stale blocks")
    parser.add_argument("--no-backup", action="store_true")
    parser.add_argument(
        "--self-test",
        action="store_true",
        help="rebuild every consistent map from its own sequence and require a "
        "byte-for-byte match with what SnapGene wrote",
    )
    args = parser.parse_args(argv)

    cfg = _config.load()
    directory = cfg.path("plasmid_dir", args.plasmid_dir)
    reference = [read_map(p, cfg) for p in sorted(Path(directory).glob("*.dna"))]
    laws = laws_from(reference)
    print(f"reference maps: {len(reference)}; enzyme sets with a fitted law: {len(laws)}")
    for set_id, law in laws.items():
        print(
            f"  set {set_id}: offset[0] = {law.slope}*len + {law.intercept}, "
            f"groups at {law.boundaries}"
        )

    if args.self_test:
        df_ = df(cfg)
        checked = failed = 0
        for m in reference:
            if m.block is None or not m.consistent():
                continue
            law = laws.get(m.block.set_id())
            if law is None:
                continue
            rebuilt = rebuild(m.block, m.sequence, m.circular, law)
            original = df_.find_block(df_.parse_blocks(m.path.read_bytes()), ENZYME_BLOCK)
            checked += 1
            if encode(rebuilt) != original.payload:
                failed += 1
                print(f"  MISMATCH {m.path.name}")
        print(f"\nself-test: {checked} maps rebuilt from sequence, {failed} mismatches")
        return 1 if failed else 0

    targets = list(args.file) or [m.path for m in reference]
    if args.match:
        keep = re.compile(args.match)
        targets = [p for p in targets if keep.search(p.name)]

    stale = []
    for path in targets:
        m = read_map(path, cfg)
        if m.block is None:
            print(f"NO ENZYME BLOCK {path.name}")
            continue
        if m.consistent():
            continue
        actual = recompute(m.sequence, m.circular, m.block.patterns)
        wrong = sum(1 for a, b in zip(m.block.positions, actual, strict=True) if a != b)
        law = laws.get(m.block.set_id())
        print(
            f"STALE {path.name}: {wrong}/{len(m.block.patterns)} patterns"
            + ("" if law else "  [no fitted law for this enzyme set]")
        )
        if law is not None:
            stale.append((m, law))

    print(f"\n{len(targets)} file(s) checked, {len(stale)} rebuildable")
    if not stale or not args.apply:
        if stale:
            print("report only; pass --apply to rewrite them")
        return 0

    stamp = time.strftime("%Y%m%d_%H%M%S")
    backup_dir = None if args.no_backup else cfg.backup_dir(stale[0][0].path)
    for m, law in stale:
        write_block(
            m.path, rebuild(m.block, m.sequence, m.circular, law), backup_dir, stamp, cfg
        )
        print(f"rebuilt {m.path.name}")
    if backup_dir is not None:
        print(f"backups: {backup_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
