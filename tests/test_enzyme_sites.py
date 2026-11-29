"""The restriction-site block (type 3) is rebuilt for the product, not copied.

Everything here is synthetic: a 120 bp sequence, four invented recognition
patterns, and an offset law chosen by the test. No SnapGene-written map is
needed, because the tests check the rules the module implements, not SnapGene's
own numbers.
"""

from __future__ import annotations

import dna_edit
import enzyme_sites
import pytest
import verify_product

PATTERNS = ["GAATTC", "GGGGG", "CAGTC", "ACGTAC"]
# seven group offsets drawn from the four patterns; slope and intercept are arbitrary
LAW = enzyme_sites.OffsetLaw(boundaries=[0, 1, 2, 2, 3, 4, 4], slope=2, intercept=100)

START, END = 35, 50          # the window replaced in test_dna_edit.py
NEW = "TGAATTCA"             # 8 nt, carries one GAATTC; delta = 8 - 16 = -8
DELTA = len(NEW) - (END - START + 1)
DROP = ["middle"]


def _block(dna_format, path):
    raw = dna_format.find_block(dna_format.parse_blocks(path.read_bytes()), 3)
    return None if raw is None else enzyme_sites.decode(raw.payload)


@pytest.fixture
def with_enzymes(make_dna):
    seq = ("aaaaaaaaaaaaaaaaaaaa" "cccccccccc" "gggggggggggggggggggg" "tttttttttt"
           "acgtacgtacgtacgtacgt" "cagtcagtcagtcagtcagtcagtcagtcagtcagtcagt")
    path = make_dna(seq, features=[("left", 1, 20), ("middle", 30, 45), ("right", 60, 80)],
                    enzymes=(PATTERNS, LAW))
    return path, seq


# ------------------------------------------------------------------ the block

def test_encode_decode_round_trip(with_enzymes, dna_format):
    path, _ = with_enzymes
    block = _block(dna_format, path)
    raw = dna_format.find_block(dna_format.parse_blocks(path.read_bytes()), 3).payload
    assert enzyme_sites.encode(block) == raw


def test_sites_are_found_on_the_forward_strand_only():
    seq = "AAGAATTCAAGAATTCAA"
    assert enzyme_sites.find_sites(seq, False, "GAATTC") == [2, 10]


def test_a_circular_map_counts_a_site_across_the_origin():
    seq = "TTCAAAAAAAGAA"                    # GAATTC wraps: ...GAA | TTC...
    assert enzyme_sites.find_sites(seq, True, "GAATTC") == [10]
    assert enzyme_sites.find_sites(seq, False, "GAATTC") == []


def test_an_ambiguity_code_in_the_sequence_counts_only_when_it_cannot_be_anything_else():
    # R is A or G, and the pattern D allows A, G and T: certain, so it counts.
    assert enzyme_sites.find_sites("CCRG", False, "CCDG") == [0]
    # N could be anything, including C, which D does not allow: it does not count.
    assert enzyme_sites.find_sites("CCNG", False, "CCDG") == []


def test_the_block_matches_the_sequence_it_was_built_from(with_enzymes, dna_format):
    path, seq = with_enzymes
    block = _block(dna_format, path)
    assert block.positions == enzyme_sites.recompute(seq, True, PATTERNS)
    assert block.counts == [len(p) for p in block.positions]
    assert block.counts[1] == 16                # GGGGG, 31..50 is twenty G
    assert enzyme_sites.read_map(path).consistent()


# ------------------------------------------------------------------ the law

def test_the_offset_law_is_fitted_from_maps_of_different_lengths(make_dna, dna_format):
    paths = []
    for n, tail in enumerate(("", "acgtac", "acgtacacgtac")):
        seq = "gaattc" + "a" * 40 + "ggggg" + "cagtc" * 3 + tail
        paths.append(make_dna(seq, name=f"m{n}.dna", enzymes=(PATTERNS, LAW)))
    maps = [enzyme_sites.read_map(p) for p in paths]
    laws = enzyme_sites.laws_from(maps)
    assert list(laws) == [maps[0].block.set_id()]
    law = laws[maps[0].block.set_id()]
    assert (law.slope, law.intercept) == (LAW.slope, LAW.intercept)
    for m in maps:
        assert law.build(len(m.sequence), m.block.counts) == m.block.offsets


def test_one_reference_map_is_not_enough_to_fit_a_law(with_enzymes):
    path, _ = with_enzymes
    m = enzyme_sites.read_map(path)
    with pytest.raises(enzyme_sites.EnzymeBlockError, match="at least two"):
        enzyme_sites.fit_law([(len(m.sequence), m.block)])


def test_a_stale_block_is_reported_as_inconsistent(with_enzymes, dna_format):
    path, seq = with_enzymes
    stale = enzyme_sites.read_map(path)
    other = enzyme_sites.recompute(seq[:60] + "a" + seq[60:], True, PATTERNS)
    stale.block.positions = other
    stale.block.counts = [len(p) for p in other]
    assert not stale.consistent()


# --------------------------------------------------- dna_edit rebuilds block 3

def _build(path, **kw):
    bb = dna_edit.Backbone(str(path))
    kw.setdefault("drop_features", DROP)
    return bb, dna_edit.build(bb, START, END, NEW, **kw)


def test_the_product_gets_its_own_sites(with_enzymes, dna_format, tmp_path):
    path, seq = with_enzymes
    _, data = _build(path, enzyme_law=LAW)
    out = tmp_path / "product.dna"
    out.write_bytes(data)
    product = seq[:START - 1] + NEW + seq[END:]

    block = _block(dna_format, out)
    assert block.positions == enzyme_sites.recompute(product, True, PATTERNS)
    assert block.counts == [len(p) for p in block.positions]
    assert block.positions[0] == [START]        # the new GAATTC, 0-based
    assert block.positions[1] == []             # the GGGGG run was replaced
    assert block.offsets == LAW.build(len(product), block.counts)
    assert enzyme_sites.read_map(out).consistent()


def test_a_copied_block_would_have_been_wrong(with_enzymes, dna_format):
    """The failure the rebuild prevents: the backbone's sites on the product."""
    path, seq = with_enzymes
    backbone_block = _block(dna_format, path)
    product = seq[:START - 1] + NEW + seq[END:]
    truth = enzyme_sites.recompute(product, True, PATTERNS)
    assert backbone_block.positions != truth


def test_a_backbone_with_a_site_block_needs_an_offset_law(with_enzymes):
    path, _ = with_enzymes
    bb = dna_edit.Backbone(str(path))
    with pytest.raises(SystemExit, match="enzyme law"):
        dna_edit.build(bb, START, END, NEW, drop_features=DROP)


def test_a_backbone_without_a_site_block_needs_no_law(plasmid):
    path, _ = plasmid
    bb = dna_edit.Backbone(str(path))
    dna_edit.build(bb, START, END, NEW, drop_features=DROP)      # does not raise


# ------------------------------------------------------ verify_product checks it

def test_verify_accepts_a_rebuilt_block(with_enzymes, tmp_path):
    path, _ = with_enzymes
    _, data = _build(path, enzyme_law=LAW, add_feature=dict(name="insert"))
    out = tmp_path / "product.dna"
    out.write_bytes(data)
    assert verify_product.check(str(path), str(out), START, END, NEW,
                                feature="insert", dropped=DROP) == []


def test_verify_catches_a_block_copied_from_the_backbone(with_enzymes, dna_format, tmp_path):
    path, _ = with_enzymes
    _, data = _build(path, enzyme_law=LAW, add_feature=dict(name="insert"))
    backbone_raw = dna_format.find_block(dna_format.parse_blocks(path.read_bytes()), 3)
    blocks = dna_format.parse_blocks(data)
    for i, b in enumerate(blocks):
        if b.type_id == 3:
            blocks[i] = backbone_raw
    out = tmp_path / "product.dna"
    out.write_bytes(dna_format.serialize_blocks(blocks))
    errs = verify_product.check(str(path), str(out), START, END, NEW,
                                feature="insert", dropped=DROP)
    assert any("restriction-site block" in e for e in errs), errs


def test_verify_catches_a_missing_block(with_enzymes, dna_format, tmp_path):
    path, _ = with_enzymes
    _, data = _build(path, enzyme_law=LAW, add_feature=dict(name="insert"))
    blocks = [b for b in dna_format.parse_blocks(data) if b.type_id != 3]
    out = tmp_path / "product.dna"
    out.write_bytes(dna_format.serialize_blocks(blocks))
    errs = verify_product.check(str(path), str(out), START, END, NEW,
                                feature="insert", dropped=DROP)
    assert any("missing" in e for e in errs), errs


# ------------------------------------------------------------------ the command line

def _reference_maps(make_dna):
    for n, tail in enumerate(("", "acgtac", "acgtacacgtac")):
        seq = "gaattc" + "a" * 40 + "ggggg" + "cagtc" * 3 + tail
        make_dna(seq, name=f"m{n}.dna", enzymes=(PATTERNS, LAW))


def test_self_test_rebuilds_every_consistent_map_byte_for_byte(make_dna, tmp_path, capsys):
    _reference_maps(make_dna)
    assert enzyme_sites.main(["--plasmid-dir", str(tmp_path), "--self-test"]) == 0
    assert "3 maps rebuilt from sequence, 0 mismatches" in capsys.readouterr().out


def test_a_stale_map_is_reported_and_only_rewritten_on_request(
        make_dna, dna_format, tmp_path, capsys):
    _reference_maps(make_dna)
    stale = tmp_path / "m1.dna"
    blocks = dna_format.parse_blocks(stale.read_bytes())
    for i, b in enumerate(blocks):
        if b.type_id == 0:                      # the GAATTC site edited away, block 3 left behind
            blocks[i] = dna_format.Block(0, b.payload[:1] + b"tttttt" + b.payload[7:])
    edited = dna_format.serialize_blocks(blocks)
    stale.write_bytes(edited)
    target = ["--plasmid-dir", str(tmp_path), "--file", str(stale)]

    assert enzyme_sites.main(target) == 0
    assert "STALE m1.dna" in capsys.readouterr().out
    assert stale.read_bytes() == edited                       # report only

    assert enzyme_sites.main(target + ["--apply", "--no-backup"]) == 0
    assert enzyme_sites.read_map(stale).consistent()
