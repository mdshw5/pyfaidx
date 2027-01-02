import pytest

from pyfaidx import Fasta
from pyfaidx.cli import main

NAMES = ['Zo\u00eb', '\u03b2-globin']


@pytest.fixture(params=NAMES, ids=ascii)
def record(request, tmp_path):
    fasta = tmp_path / 'names.fa'
    fasta.write_bytes('>{0}\nACGT\n'.format(request.param).encode('utf-8'))
    return fasta, request.param


def test_index_is_utf8(record):
    fasta, name = record
    with Fasta(fasta) as genome:
        assert list(genome.keys()) == [name]
        assert str(genome[name][:]) == 'ACGT'
    index = fasta.with_name('names.fa.fai').read_text(encoding='utf-8')
    assert index.startswith(name + '\t')


def test_index_from_samtools(record):
    fasta, name = record
    offset = len(name.encode('utf-8')) + 2
    fasta.with_name('names.fa.fai').write_bytes(
        '{0}\t4\t{1}\t4\t5\n'.format(name, offset).encode('utf-8'))
    with Fasta(fasta) as genome:
        assert list(genome.keys()) == [name]


@pytest.mark.parametrize('rebuild', [False, True])
def test_index_of_an_older_version(tmp_path, rebuild):
    fasta = tmp_path / 'names.fa'
    fasta.write_bytes('>A\nACGT\n>Zo\u00eb\nACGT\n'.encode('utf-8'))
    index = tmp_path / 'names.fa.fai'
    index.write_text('A\t4\t3\t4\t5\nZo\u00eb\t4\t14\t4\t5\n')
    before = index.read_bytes()
    with Fasta(fasta, rebuild=rebuild) as genome:
        assert list(genome.keys()) == ['A', 'Zo\u00eb']
        assert str(genome['Zo\u00eb'][:]) == 'ACGT'
    assert index.read_bytes() == before


@pytest.mark.parametrize('split', [False, True])
def test_cli_writes_utf8(record, split, monkeypatch):
    fasta, name = record
    monkeypatch.chdir(fasta.parent)
    if split:
        main([str(fasta), '--split-files'])
        output = fasta.with_name(name + '.fa')
    else:
        output = fasta.with_name('out.fa')
        main([str(fasta), '--out', str(output)])
    assert output.read_text(encoding='utf-8') == '>{0}\nACGT\n'.format(name)
