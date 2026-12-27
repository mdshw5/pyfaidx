import pytest
from pyfaidx import Sequence, complement

seq = Sequence(name='KF435150.1', seq='TTGAAGATTTTGCATGCAGCAGGTGCGCAAGGTGAAATGTTCACTGTTAAA',
                    start=100, end=150)

seq_invalid = Sequence(name='KF435150.1', seq='TTGAAGATTTPGCATGCAGCAGGTGCGCAAGGTGAAATNTTCACTGTTAAA',
                    start=100, end=150)

comp_valid = 'TTGAAGATTTnGCATGCAGCAGGtgccaAGGTGAAATGTTNACTGTTAAA'

comp_invalid = 'TTGAAGATTTnGCATGCAGCPQGtgccaAGGTGAAATGTTNACTGTTAAA'

def test_negate():
    assert str(-seq) == str(seq.complement[::-1])

def test_negate_metadata():
    # Negate should affect __repr__ the same way as reverse and complement
    seq_neg = -seq
    assert seq_neg.__repr__() == seq.complement[::-1].__repr__()

@pytest.mark.xfail(raises=ValueError)
def test_seq_invalid():
    seq_invalid.complement()

def test_integer_index():
    assert seq[1].seq == 'T'

def test_slice_index():
    assert seq[0:10].seq == 'TTGAAGATTT'

def test_reverse_complement_slice_coordinates():
    s = Sequence(name='contig1', seq='ACGTA', start=1, end=5)
    rc = s.reverse.complement
    assert rc[0:3].seq == 'TAC'
    assert rc[0:3].fancy_name == 'contig1:5-3 (complement)'

def test_reverse_complement_slice_coordinates_middle():
    s = Sequence(name='contig1', seq='ACGTA', start=1, end=5)
    rc = s.reverse.complement
    assert rc[1:4].seq == 'ACG'
    assert rc[1:4].fancy_name == 'contig1:4-2 (complement)'

def test_reverse_complement_slice_coordinates_end():
    s = Sequence(name='contig1', seq='ACGTA', start=1, end=5)
    rc = s.reverse.complement
    assert rc[2:5].seq == 'CGT'
    assert rc[2:5].fancy_name == 'contig1:3-1 (complement)'

@pytest.mark.xfail(raises=ValueError)
def test_comp_invalid():
    complement(comp_invalid)

@pytest.mark.xfail(raises=ValueError)
def test_check_coordinates():
    x = Sequence(name='KF435150.1', seq='TTGAAGATTTTGCATGCAGCAGGTGCGCAAGGTGAAATGTTCACTGTTAAA',
                 start=100, end=110)
    _ = x[:]

def test_comp_valid():
    assert complement(comp_valid).startswith("AACTTCTAAAnCG")
    assert complement(complement(comp_valid)) == comp_valid

def test_comp_empty():
    assert complement('') == ''


@pytest.mark.parametrize("code,bases", [
    ("A", "A"), ("C", "C"), ("G", "G"), ("T", "T"),
    ("R", "AG"), ("Y", "CT"), ("S", "CG"), ("W", "AT"),
    ("K", "GT"), ("M", "AC"), ("B", "CGT"), ("D", "AGT"),
    ("H", "ACT"), ("V", "ACG"), ("N", "ACGT"),
])
def test_gc_iupac_matches_concrete_bases(code, bases):
    expected = sum(base in "GC" for base in bases) / len(bases)
    assert Sequence(seq=code + code.lower()).gc_iupac == pytest.approx(expected)


def test_gc_strict_ignores_ambiguous_bases_and_gaps():
    assert Sequence(seq="aCgGtNnRys-").gc_strict == 3 / 5


@pytest.mark.parametrize("seq", ["", "NnRys-"])
def test_gc_strict_no_canonical_bases(seq):
    with pytest.raises(ZeroDivisionError):
        Sequence(seq=seq).gc_strict


def test_orientation_without_coordinates():
    assert Sequence('chr1', 'ACGT').orientation is None
    assert Sequence('chr1', 'ACGT', start=1, end=None).orientation is None
    assert Sequence('chr1', 'ACGT', start=None, end=4).orientation is None
    assert Sequence('chr1', 'ACGT', start=1, end=4)[::2].orientation is None
    assert Sequence('chr1', 'ACGT').complement.orientation is None
    # zero-based half-open coordinates (one_based_attributes=False) can start at 0
    zero = Sequence('chr1', 'ACGT', start=0, end=4)
    assert zero.orientation == 1
    assert (-zero).orientation == -1
