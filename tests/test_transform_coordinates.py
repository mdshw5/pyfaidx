from types import SimpleNamespace

import pytest

from pyfaidx.cli import transform_sequence


@pytest.mark.parametrize('start,end,left,right', [
    (None, None, 0, 10),
    (0, 1, 0, 1),
    (2, 7, 2, 7),
    (4, 20, 4, 10),
    (-3, None, 7, 10),
    (5, 5, 5, 5),
])
def test_coordinate_transforms(start, end, left, right):
    fasta = {'chr1': range(10)}
    args = SimpleNamespace(transform='bed', no_output=False)
    assert transform_sequence(args, fasta, 'chr1', start, end) == (
        'chr1\t{}\t{}\n'.format(left, right)
    )
    args.transform = 'chromsizes'
    assert transform_sequence(args, fasta, 'chr1', start, end) == (
        'chr1\t{}\n'.format(right - left)
    )
