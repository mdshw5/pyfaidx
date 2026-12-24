import pytest

from pyfaidx import Fasta, Sequence


@pytest.mark.parametrize('one_based', [False, True])
@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('comp', [False, True])
@pytest.mark.parametrize('index', [0, 2, -1, -5])
def test_integer_coordinates_match_selected_base(one_based, reverse, comp, index):
    start = 1 if one_based else 0
    sequence = Sequence('chr1', 'ACGTA', start=start, end=5)
    labels = [(i, i + int(not one_based)) for i in range(start, start + 5)]
    if reverse:
        sequence = sequence.reverse
        labels = [pair[::-1] for pair in labels[::-1]]
    if comp:
        sequence = sequence.complement
    selected = sequence[index]
    assert selected.seq == sequence.seq[index]
    assert (selected.start, selected.end) == labels[index]
    assert selected.comp is comp
    assert selected[:].fancy_name == selected.fancy_name


@pytest.mark.parametrize('comp', [False, True])
def test_integer_without_coordinates_preserves_complement(comp):
    sequence = Sequence('chr1', 'ACGTA', comp=comp)
    selected = sequence[-1]
    assert selected.seq == 'A'
    assert selected.start is None
    assert selected.end is None
    assert selected.comp is comp


@pytest.mark.parametrize('index', [-6, -10, 5, 10])
def test_integer_outside_sequence_raises(index):
    sequence = Sequence('chr1', 'ACGTA', start=1, end=5)
    with pytest.raises(IndexError):
        sequence[index]


@pytest.mark.parametrize('index', [-1, 0])
def test_integer_empty_sequence_raises(index):
    with pytest.raises(IndexError):
        Sequence('chr1', '')[index]


@pytest.mark.parametrize('dtype', ['int8', 'int64', 'uint8'])
def test_numpy_integer_index(tmp_path, dtype):
    numpy = pytest.importorskip('numpy')
    path = tmp_path / 'numpy.fa'
    path.write_bytes(b'>a\n' + b'A' * 299 + b'C\n')
    index = getattr(numpy, dtype)(1)
    assert Sequence('a', 'ACGT')[index].seq == 'C'
    with Fasta(str(path), mutable=True) as fasta:
        assert fasta['a'][index].seq == 'A'
        fasta['a'][index] = 'G'
        assert fasta['a'][:3].seq == 'AGA'
    if dtype != 'uint8':
        with Fasta(str(path)) as fasta:
            assert fasta['a'][getattr(numpy, dtype)(-1)].seq == 'C'
