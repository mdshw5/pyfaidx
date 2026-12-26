import os
import tempfile
import pytest
from pyfaidx import Sequence, wrap_sequence

def test_wrap_sequence_preserves_newline():
    seq = 'ACTG' * 5  # 20 bases
    # Try all common newlines
    for newline in ['\n', '\r\n', '\r']:
        lines = list(wrap_sequence(7, seq, newline=newline))
        # All lines except last should end with the correct newline
        for l in lines:
            assert l.endswith(newline)
        # Join and split to check round-trip
        joined = ''.join(lines)
        split = joined.split(newline)
        # The last split element should be empty (trailing newline)
        assert split[-1] == ''
        # The sequence reconstructed (without newlines) should match original
        assert ''.join(split[:-1]) == seq


@pytest.mark.parametrize('width, expected', [
    (4, ['ACGT\n']),
    (3, ['ACG\n', 'T\n']),
    (10000, ['ACGT\n']),
])
def test_wrap_sequence_line_boundaries(width, expected):
    assert list(wrap_sequence(width, 'ACGT')) == expected


def test_wrap_sequence_padding_and_iterators():
    assert list(wrap_sequence(3, 'ACGT', fillvalue='N')) == ['ACG\n', 'TNN\n']
    assert list(wrap_sequence(3, iter(['AC', 'G', 'T', 'N']))) == ['ACGT\n', 'N\n']


def test_wrap_sequence_non_string_padding():
    # An empty Sequence compares equal to '' but str.join cannot use it.
    with pytest.raises(TypeError):
        list(wrap_sequence(3, 'ACGT', fillvalue=Sequence('chr1', '')))


if __name__ == '__main__':
    pytest.main([__file__])
