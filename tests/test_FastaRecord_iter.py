import os
import pytest
from pyfaidx import Fasta
from itertools import chain

path = os.path.dirname(__file__)
os.chdir(path)

@pytest.fixture
def remove_index():
    yield
    try:
        os.remove('data/genes.fasta.fai')
    except EnvironmentError:
        pass  # some tests may delete this file

def test_fetch_whole_fasta():
    expect = [line.rstrip('\n') for line in open('data/genes.fasta') if line[0] != '>']
    result = list(chain(*([line for line in record] for record in Fasta('data/genes.fasta', as_raw=True))))
    assert expect == result

def test_line_len():
    fasta = Fasta('data/genes.fasta')
    for record in fasta:
        assert len(next(iter(record))) == fasta.faidx.index[record.name].lenc

def test_reverse_iter_empty_record(tmp_path):
    fasta_path = tmp_path / "empty.fa"
    fasta_path.write_text(">empty\n>seq\nAC\n")
    with Fasta(str(fasta_path), as_raw=True) as fasta:
        assert list(reversed(fasta["empty"])) == list(iter(fasta["empty"])) == [""]

def test_reverse_iter(remove_index):
    expect = list(chain(*([line[::-1] for line in record][::-1] for record in Fasta('data/genes.fasta', as_raw=True))))
    result = list(chain(*([line for line in reversed(record)] for record in Fasta('data/genes.fasta', as_raw=True))))
    for a, b in zip(expect, result):
        print(a, b)
    assert expect == result
