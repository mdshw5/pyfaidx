import os
import sys
import pytest
from pyfaidx import Fasta

path = os.path.dirname(__file__)
os.chdir(path)

@pytest.fixture
def remove_index():
    yield
    try:
        os.remove('data/genes.fasta.fai')
    except EnvironmentError:
        pass  # some tests may delete this file
    
def test_negative_integer_index(tmp_path):
    fasta_path = tmp_path / 'two.fa'
    fasta_path.write_bytes(b'>first\nACGT\n>last\nTTAA\n')
    with Fasta(str(fasta_path)) as fasta:
        assert str(fasta[-1]) == 'TTAA'
        assert str(fasta[-2]) == 'ACGT'
        for idx in (-3, 2, -(sys.maxsize + 2), sys.maxsize + 1):
            with pytest.raises(IndexError, match=f'Index {idx} out of range'):
                fasta[idx]
    with Fasta(str(fasta_path), filt_function=lambda x: False) as empty_fasta:
        for idx in (0, -1):
            with pytest.raises(IndexError, match=f'Index {idx} out of range'):
                empty_fasta[idx]

def test_integer_slice():
    fasta = Fasta('data/genes.fasta')
    expect = fasta['AB821309.1'][:100].seq
    result = fasta[0][:100].seq
    assert expect == result

def test_integer_index(remove_index):
    fasta = Fasta('data/genes.fasta')
    expect = fasta['AB821309.1'][100].seq
    result = fasta[0][100].seq
    assert expect == result

@pytest.mark.xfail(raises=IndexError)
def test_integer_index_out_of_bounds(remove_index):
    fasta = Fasta('data/genes.fasta')
    # This should raise an error because the index is out of bounds
    result = fasta[100]

@pytest.mark.xfail(raises=TypeError)
def test_integer_index_invalid_type(remove_index):
    fasta = Fasta('data/genes.fasta')
    # This should raise an error because the index is not an integer or string
    result = fasta[0.5]

@pytest.mark.xfail(raises=KeyError)
def test_integer_index_invalid_key(remove_index):
    fasta = Fasta('data/genes.fasta')
    # This should raise an error because the key does not exist
    result = fasta['non_existent_key']