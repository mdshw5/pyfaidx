import os
import filecmp
import pytest
from pyfaidx import BedError, FetchError, FastaNotFoundError, Fasta, Faidx, ucsc_split
from pyfaidx.cli import detect_fasta_newline, main
from tempfile import NamedTemporaryFile

path = os.path.dirname(__file__)
os.chdir(path)

@pytest.fixture
def remove_index():
    yield
    try:
        os.remove('data/genes.fasta.fai')
    except EnvironmentError:
        pass  # some tests may delete this file

def test_short_line_lengths():
    with pytest.raises(BedError):
        main(['data/genes.fasta', '--bed', 'data/malformed.bed'])

def test_fetch_whole_file():
    main(['data/genes.fasta'])

def test_split_entry():
    main(['--split-files', 'data/genes.fasta', 'KF435150.1'])
    assert os.path.exists('KF435150.1.fasta')
    os.remove('KF435150.1.fasta')


@pytest.mark.parametrize('options, expected, masked', [
    ([], ['>chr1', 'ACGT', '>chr2', 'TTAA'], None),
    (['-i', 'bed'], ['chr1\t0\t4', 'chr2\t0\t4'], None),
    (['-i', 'chromsizes'], ['chr1\t4', 'chr2\t4'], None),
    (['-i', 'nucleotide'], ['name\tstart\tend\tA\tT\tC\tG\tN\tothers',
                            'chr1\t1\t4\t1\t1\t1\t1\t0\t0',
                            'chr2\t1\t4\t2\t2\t0\t0\t0\t0'], None),
    (['-i', 'transposed'], ['chr1\t1\t4\tACGT', 'chr2\t1\t4\tTTAA'], None),
    (['-a', '1,100'], ['>chr1', 'ACGT', '>chr2', 'TTAA'], None),
    (['-m'], [], (b'NNNN', b'NNNN')),
    (['-M'], [], (b'acgt', b'ttaa')),
])
def test_unknown_name_is_skipped(tmp_path, capsys, options, expected, masked):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGT\n>chr2\nTTAA\n')

    main(options + [str(fasta), 'chr1', 'chrUn', 'chr2'])

    captured = capsys.readouterr()
    assert captured.out.splitlines() == expected
    assert captured.err == 'warning: chrUn not found in file\n'
    if masked:
        assert fasta.read_bytes() == b'>chr1\n%s\n>chr2\n%s\n' % masked


@pytest.mark.parametrize('options, expected_files', [
    ([], {'chr1.fa': '>chr1\nACGT\n', 'chr2.fa': '>chr2\nTTAA\n'}),
    (['-i', 'nucleotide'], {
        'chr1.fa': 'name\tstart\tend\tA\tT\tC\tG\tN\tothers\nchr1\t1\t4\t1\t1\t1\t1\t0\t0\n',
        'chr2.fa': 'name\tstart\tend\tA\tT\tC\tG\tN\tothers\nchr2\t1\t4\t2\t2\t0\t0\t0\t0\n',
    }),
])
def test_split_files_skips_unknown_name(tmp_path, monkeypatch, capsys, options, expected_files):
    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGT\n>chr2\nTTAA\n')

    main(['--split-files', *options, str(fasta), 'chr1', 'chrUn', 'chr2'])

    captured = capsys.readouterr()
    assert captured.out == ''
    assert captured.err == 'warning: chrUn not found in file\n'
    assert not (tmp_path / 'chrUn.fa').exists()
    for filename, content in expected_files.items():
        assert (tmp_path / filename).read_text() == content


@pytest.mark.parametrize('options, expected, masked', [
    (['-i', 'bed'], ['chr1\t0\t2', 'chr2\t0\t2'], None),
    (['-m'], [], (b'NNGT', b'NNAA')),
    (['-M'], [], (b'acGT', b'ttAA')),
])
def test_bed_unknown_name_is_skipped(tmp_path, capsys, options, expected, masked):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGT\n>chr2\nTTAA\n')
    bed = tmp_path / 'regions.bed'
    bed.write_text('chr1\t0\t2\nchrUn\t0\t2\nchr2\t0\t2\n')

    main(options + ['--bed', str(bed), str(fasta)])

    captured = capsys.readouterr()
    assert captured.out.splitlines() == expected
    assert captured.err == 'warning: chrUn not found in file\n'
    if masked:
        assert fasta.read_bytes() == b'>chr1\n%s\n>chr2\n%s\n' % masked


@pytest.mark.parametrize('options', [['-g', 'chr1'], ['-v', '-g', 'chrM']])
@pytest.mark.parametrize('mask, masked', [('-m', b'NNGT'), ('-M', b'acGT')])
def test_masking_applies_name_filter(tmp_path, capsys, options, mask, masked):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGT\n>chrM\nACGT\n')
    bed = tmp_path / 'regions.bed'
    bed.write_text('chr1\t0\t2\nchrM\t0\t2\n')

    main(options + [mask, '--bed', str(bed), str(fasta)])

    assert fasta.read_bytes() == b'>chr1\n%s\n>chrM\nACGT\n' % masked
    assert capsys.readouterr().err == 'warning: chrM not found in file\n'


@pytest.mark.parametrize('hardlink', [False, True])
def test_split_files_protects_input_fasta(tmp_path, monkeypatch, hardlink):
    monkeypatch.chdir(tmp_path)
    fasta = tmp_path / ('reference.fa' if hardlink else 'chr1.fa')
    original = b'>chr1 description\nACGT\n>chr2\nTTAA\n'
    fasta.write_bytes(original)
    if hardlink:
        os.link(fasta, tmp_path / 'chr1.fa')

    with pytest.raises(ValueError, match='would overwrite the input FASTA'):
        main(['--split-files', str(fasta)])
    assert fasta.read_bytes() == original


def test_split_nucleotide_headers(tmp_path, monkeypatch):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>test\nAACG\n>other\nTTN\n')
    monkeypatch.chdir(tmp_path)

    main(['--split-files', '--transform', 'nucleotide', str(fasta), 'test', 'other'])

    header = 'name\tstart\tend\tA\tT\tC\tG\tN\tothers\n'
    assert (tmp_path / 'test.fa').read_text() == header + 'test\t1\t4\t2\t0\t1\t1\t0\t0\n'
    assert (tmp_path / 'other.fa').read_text() == header + 'other\t1\t3\t0\t2\t0\t0\t1\t0\n'


@pytest.mark.parametrize('suffix', ['.fa', '.fa.gz', '.fa.bgz', '.fa.GZ'])
@pytest.mark.parametrize('path_type', [str, lambda p: p, os.fsencode])
@pytest.mark.parametrize('newline', ['\n', '\r\n'])
def test_detect_fasta_newline(tmp_path, suffix, path_type, newline):
    fasta = tmp_path / ('reference' + suffix)
    content = ('>chr1{0}ACGTACGTAC{0}GGGG{0}'.format(newline)).encode()
    if suffix.lower().endswith(('.gz', '.bgz')):
        bgzf = pytest.importorskip('Bio.bgzf')
        with bgzf.BgzfWriter(str(fasta), 'wb') as handle:
            handle.write(content)
    else:
        fasta.write_bytes(content)

    assert detect_fasta_newline(path_type(fasta)) == newline


@pytest.mark.parametrize('compressed', [False, True])
def test_crlf_input_keeps_crlf_line_endings(tmp_path, monkeypatch, compressed):
    content = b'>chr1\r\nACGTACGTAC\r\nGGGG\r\n'
    if compressed:
        bgzf = pytest.importorskip('Bio.bgzf')
        fasta = tmp_path / 'crlf.fa.gz'
        with bgzf.BgzfWriter(str(fasta), 'wb') as handle:
            handle.write(content)
    else:
        fasta = tmp_path / 'crlf.fa'
        fasta.write_bytes(content)
    monkeypatch.chdir(tmp_path)

    out_file = tmp_path / 'out.fa'
    main(['--out', str(out_file), str(fasta), 'chr1'])
    assert out_file.read_bytes() == content

    main(['--split-files', str(fasta), 'chr1'])
    assert (tmp_path / 'chr1.fa').read_bytes() == content


@pytest.mark.parametrize('filename, split_name', [
    ('reference.fa.gz', 'chr1.fa'),
    ('reference.fasta.bgz', 'chr1.fasta'),
    ('reference.fa.GZ', 'chr1.fa'),
    ('reference.gz', 'chr1'),
])
def test_split_files_drops_compression_extension(tmp_path, monkeypatch, filename, split_name):
    bgzf = pytest.importorskip('Bio.bgzf')
    fasta = tmp_path / filename
    with bgzf.BgzfWriter(str(fasta), 'wb') as handle:
        handle.write(b'>chr1\nACGT\n>chr2\nTTAA\n')
    monkeypatch.chdir(tmp_path)

    main(['--split-files', str(fasta), 'chr1'])

    with Fasta(split_name) as split:
        assert str(split['chr1']) == 'ACGT'


def test_crlf_input_avoids_double_cr_on_crlf_linesep(tmp_path, monkeypatch):
    import io
    from pyfaidx import cli

    content = b'>chr1\r\nACGTACGTAC\r\nGGGG\r\n'
    fasta = tmp_path / 'crlf.fa'
    fasta.write_bytes(content)

    raw = io.BytesIO()
    stream = io.TextIOWrapper(raw, encoding='utf-8', newline='\r\n')
    monkeypatch.setattr(os, 'linesep', '\r\n')
    monkeypatch.setattr(cli.sys, 'stdout', stream)

    main([str(fasta), 'chr1'])
    stream.flush()
    assert raw.getvalue() == content


def test_write_sequence_detects_newline_once(tmp_path, monkeypatch, capsys):
    from pyfaidx import cli

    fasta = tmp_path / 'multi.fa'
    fasta.write_bytes(b'>chr1\nACGT\n>chr2\nTGCA\n>chr3\nAAAA\n')

    calls = 0
    real_detect = cli.detect_fasta_newline

    def counting_detect(filepath):
        nonlocal calls
        calls += 1
        return real_detect(filepath)

    monkeypatch.setattr(cli, 'detect_fasta_newline', counting_detect)
    main([str(fasta)])
    assert calls == 1
    assert capsys.readouterr().out == '>chr1\nACGT\n>chr2\nTGCA\n>chr3\nAAAA\n'


def test_long_names_with_coordinates(tmp_path, capsys):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>test full description\nAACG\n')

    main(['--long-names', str(fasta), 'test:2-3'])

    assert capsys.readouterr().out == '>test full description\nAC\n'


@pytest.mark.xfail(raises=FetchError)
def test_fetch_error():
    main(['data/genes.fasta', 'KF435150.1:1-1000'])
    
def test_key_warning():
    main(['data/genes.fasta', 'foo'])
    
def test_auto_strand(tmp_path):
    """ Test that --auto-strand produces the same output as --reverse --complement"""
    fasta = tmp_path / 'genes.fasta'
    fasta.write_text('>KF435150.1\n' + ('AACCGTTA' * 50) + '\n')
    auto_strand = tmp_path / 'auto-strand.fa'
    noto_strand = tmp_path / 'reverse-complement.fa'
    main(['--auto-strand', '--no-names', '-o', str(auto_strand), str(fasta), 'KF435150.1:100-1'])
    main(['--reverse', '--complement', '--no-names', '-o', str(noto_strand), str(fasta), 'KF435150.1:1-100'])
    assert filecmp.cmp(auto_strand, noto_strand)


@pytest.mark.parametrize('regions, expected', [
    ([], 'ACGTAC\nGATT\n'),
    (['test'], 'ACGTAC\n'),
    (['test:2-5'], 'CGTA\n'),
    (['test:5-2'], 'TACG\n'),
])
def test_auto_strand_regions(tmp_path, capsys, regions, expected):
    filename = tmp_path / 'reference.fa'
    filename.write_bytes(b'>test\nACGTAC\n>other\nGATT\n')
    main(['--auto-strand', '--no-names', str(filename)] + regions)
    assert capsys.readouterr().out == expected


@pytest.mark.parametrize('region, options, expected', [
    pytest.param('test:4-3', ['--no-names'], 'AC\n', id='adjacent'),
    pytest.param('test:7-2', ['--no-names', '--size-range', '6,6'],
                 'GTTACG\n', id='size-range'),
    pytest.param('test:7-2', ['--transform', 'transposed'],
                 'test\t7\t2\tGTTACG\n', id='transposed'),
    pytest.param('test:7-2', ['--transform', 'nucleotide'],
                 'name\tstart\tend\tA\tT\tC\tG\tN\tothers\n'
                 'test\t7\t2\t1\t2\t1\t2\t0\t0\n', id='nucleotide'),
])
def test_auto_strand_descending(tmp_path, capsys, region, options, expected):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>test\nACGTAACG\n')
    main(['--auto-strand', *options, str(fasta), region])
    assert capsys.readouterr().out == expected

    
def test_regexp():
    main(['data/genes.fasta', '-g', 'XR'])

def test_not_regexp():
    main(['data/genes.fasta', '-g', 'XR','-v'])

def test_not_regexp_multi():
    main(['data/genes.fasta', '-g', 'XR', '-g', 'XM', '-v'])

@pytest.mark.xfail(raises=SystemExit)
def test_faidx_cli_invalid_args():
    """Test that the CLI raises an error for invalid arguments."""
    main(['--invalid-arg'])

@pytest.mark.xfail(raises=FastaNotFoundError)
def test_faidx_cli_missing_file():
    """Test that the CLI raises an error for a missing file."""
    main(['nonexistent_file.fasta'])

def test_faidx_cli_transform_nucleotides():
    """Test that the CLI can transform nucleotides."""
    with NamedTemporaryFile(delete=False) as temp_fasta:
        with NamedTemporaryFile(delete=False) as transform_table:
            temp_fasta.write(b'>test\nATCG\n')
            temp_fasta.close()
            result = main(['--out', transform_table.name, '--transform', 'nucleotide', temp_fasta.name ])
            assert result is None  # CLI should not return anything
            with open(transform_table.name, 'r') as f:
                content = f.read()
            # Check that the output matches the expected format
            assert content == 'name\tstart\tend\tA\tT\tC\tG\tN\tothers\n' +\
                            'test\t1\t4\t1\t1\t1\t1\t0\t0\n'
    # Clean up temporary files
    os.remove(temp_fasta.name)
    os.remove(transform_table.name)

def test_faidx_cli_transform_nucleotide_others_sorted(tmp_path, capsys):
    """Test that the others column does not depend on the hash seed."""
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>test\nYWVSRMKHDBACGTNMM\n')
    main(['--transform', 'nucleotide', str(fasta)])
    assert capsys.readouterr().out == (
        'name\tstart\tend\tA\tT\tC\tG\tN\tothers\n'
        'test\t1\t17\t1\t1\t1\t1\t1\tB:1|D:1|H:1|K:1|M:3|R:1|S:1|V:1|W:1|Y:1\n')

def test_faidx_cli_transform_transposed():
    """Test that the CLI can transform sequences to transposed format."""
    with NamedTemporaryFile(delete=False) as temp_fasta:
        with NamedTemporaryFile(delete=False) as transform_table:
            temp_fasta.write(b'>test\nATCG\n')
            temp_fasta.close()
            result = main(['--out', transform_table.name, '--transform', 'transposed', temp_fasta.name])
            assert result is None  # CLI should not return anything
            with open(transform_table.name, 'r') as f:
                content = f.read()
            # Check that the output matches the expected format
            assert content == 'test\t1\t4\tATCG\n'
    # Clean up temporary files
    os.remove(temp_fasta.name)
    os.remove(transform_table.name)

@pytest.mark.parametrize('transform, expected', [
    ('transposed', 'test\t4\t1\tGCAA\n'),
    ('nucleotide', 'name\tstart\tend\tA\tT\tC\tG\tN\tothers\n'
                   'test\t4\t1\t2\t0\t1\t1\t0\t0\n'),
])
def test_faidx_cli_transform_reverse(tmp_path, capsys, transform, expected):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>test\nAACG\n')
    main(['--reverse', '--transform', transform, str(fasta)])
    assert capsys.readouterr().out == expected


def test_faidx_cli_transform_bed():
    """Test that the CLI can transform sequences to BED format."""
    with NamedTemporaryFile(delete=False) as temp_fasta:
        with NamedTemporaryFile(delete=False) as transform_bed:
            temp_fasta.write(b'>test\nATCG\n')
            temp_fasta.close()
            result = main(['--out', transform_bed.name, '--transform', 'bed', temp_fasta.name])
            assert result is None  # CLI should not return anything
            with open(transform_bed.name, 'r') as f:
                content = f.read()
            # Check that the output matches the expected format
            assert content == 'test\t0\t4\n'
    # Clean up temporary files
    os.remove(temp_fasta.name)
    os.remove(transform_bed.name)

@pytest.mark.parametrize('compressed', [False, True])
def test_faidx_cli_transform_chromsizes(tmp_path, capsys, monkeypatch, compressed):
    """Whole-record lengths should not require fetching chromosome sequences."""
    filename = tmp_path / ('chromosomes.fa.gz' if compressed else 'chromosomes.fa')
    content = b'>chr1 description\nATCG\nATCG\n>chr2\nATCGA\n'
    if compressed:
        from Bio.bgzf import BgzfWriter
        with BgzfWriter(str(filename), 'wb') as fasta:
            fasta.write(content)
    else:
        filename.write_bytes(content)
    with Fasta(str(filename)):
        pass  # Build the indexes before checking indexed retrieval.

    def unexpected_fetch(*args, **kwargs):
        pytest.fail('chromsizes fetched sequence instead of using the index')

    monkeypatch.setattr(Faidx, 'fetch', unexpected_fetch)
    main(['--transform', 'chromsizes', str(filename)])
    assert capsys.readouterr().out == 'chr1\t8\nchr2\t5\n'

def test_faidx_cli_size_range():
    """Test that the CLI can handle size range arguments."""
    with NamedTemporaryFile(delete=False) as temp_fasta:
        with NamedTemporaryFile(delete=False) as output_file:
            temp_fasta.write(b'>test1\nATCG\n' + b'>test2\nAT\n' + b'>test3\nATCGTAGC\n')
            temp_fasta.close()
            result = main(['--size-range', '3,5', '--out', output_file.name, temp_fasta.name])
            assert result is None  # CLI should not return anything
            # Check that the output contains only sequences within the size range
            with open(output_file.name, 'r') as f:
                content = f.read()
            assert '>test1' in content
            assert '>test2' not in content
            assert '>test3' not in content
    # Clean up temporary files
    os.remove(temp_fasta.name)
    os.remove(output_file.name)

def test_default_seq_length():
    """Test that passing a default sequence > 1 raises an error."""
    with pytest.raises(SystemExit):
        main(['data/genes.fasta', '--default-seq', 'NN'])

def test_faidx_exit_on_missing_file(remove_index):
    """Test that Faidx.__exit__ does not raise AttributeError if file is missing. (#229)"""
    class FaidxWrapper:
        def __init__(self):
            try:
                self.obj = Faidx('nonexistent_file.fasta')
            except Exception:
                pass
        def __del__(self):
            # Should not raise AttributeError
            if hasattr(self, 'obj'):
                del self.obj


    wrapper = FaidxWrapper()
    # Deleting wrapper should not raise AttributeError
    try:
        del wrapper
    except AttributeError as e:
        pytest.fail(f"Unexpected AttributeError on __del__: {e}")

def test_faidx_sequence_masking_default():
    import time
    with NamedTemporaryFile(delete=False) as temp_fasta:
        temp_fasta.write(b'>test\nATCG\n')
        temp_fasta_name = temp_fasta.name
    result = main(['--mask-with-default-seq', '--default-seq', 'N', temp_fasta_name, 'test:1-2'])
    assert result is None  # CLI should not return anything
    with open(temp_fasta_name, 'r') as f:
        content = f.read()
    # Check that the output matches the expected format
    assert content == '>test\nNNCG\n'
    # Clean up temporary files
    os.remove(temp_fasta_name)

def test_faidx_sequence_masking_case():
    with NamedTemporaryFile(delete=False) as temp_fasta:
        temp_fasta.write(b'>test\nATCG\n')
        temp_fasta_name = temp_fasta.name
    result = main(['--mask-by-case', temp_fasta_name, 'test:1-2'])
    assert result is None  # CLI should not return anything
    with open(temp_fasta_name, 'r') as f:
        content = f.read()
    # Check that the output matches the expected format
    assert content == '>test\natCG\n'
    # Clean up temporary files
    os.remove(temp_fasta_name)


@pytest.mark.parametrize('transform', ['bed', 'chromsizes', 'nucleotide', 'transposed'])
def test_faidx_transform_no_output(tmp_path, capsys, transform):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nATCG\n')

    main([str(fasta), '--no-output', '--transform', transform])

    assert capsys.readouterr().out == ''
    assert fasta.with_suffix('.fa.fai').is_file()


def test_faidx_transform_no_output_rejects_malformed_bed(tmp_path):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nATCG\n')
    bed = tmp_path / 'regions.bed'
    bed.write_text('chr1\t0\t2\nchr1\t0\n')

    with pytest.raises(BedError):
        main([str(fasta), '--bed', str(bed), '--no-output', '--transform', 'bed'])


@pytest.mark.parametrize('action, selected', [
    ('first', 0), ('last', 2), ('longest', 1), ('shortest', 2)])
@pytest.mark.parametrize('mode', ['extract', 'transform', 'soft-mask', 'hard-mask'])
def test_faidx_cli_duplicates_action(tmp_path, capsys, action, selected, mode):
    sequences = ['AAAA', 'CCCCCC', 'TT']
    filename = tmp_path / 'duplicates.fa'
    filename.write_bytes(''.join('>chr1\n' + seq + '\n' for seq in sequences).encode())
    args = [str(filename)]
    if mode == 'extract':
        args += ['--no-names']
    elif mode == 'transform':
        args += ['--transform', 'transposed']
    elif mode == 'soft-mask':
        args += ['chr1:1-2', '--mask-by-case']
    else:
        args += ['chr1:1-2', '--mask-with-default-seq', '--default-seq', 'N']
    args += ['--duplicates-action', action]

    main(args)
    output = capsys.readouterr().out
    sequence = sequences[selected]
    if mode == 'extract':
        assert output == sequence + '\n'
    elif mode == 'transform':
        assert output == 'chr1\t1\t{}\t{}\n'.format(len(sequence), sequence)
    else:
        assert output == ''
        prefix = sequence[:2].lower() if mode == 'soft-mask' else 'NN'
        sequences[selected] = prefix + sequence[2:]
    assert filename.read_text() == ''.join('>chr1\n' + seq + '\n' for seq in sequences)


@pytest.mark.parametrize('action', [[], ['--duplicates-action', 'stop']])
def test_faidx_cli_duplicate_names_stop(tmp_path, action):
    filename = tmp_path / 'duplicates.fa'
    filename.write_bytes(b'>chr1\nAAAA\n>chr1\nTT\n')
    with pytest.raises(ValueError, match='Duplicate key "chr1"'):
        main([str(filename)] + action)


@pytest.mark.parametrize('options, masked', [([], b'NNNN'), (['-s', 'T'], b'TTTT')])
def test_cli_hard_mask_bed_default_seq(tmp_path, options, masked):
    fasta = tmp_path / 'mask.fa'
    fasta.write_bytes(b'>chr1\nACGTACGT\n')
    bed = tmp_path / 'regions.bed'
    bed.write_text('chr1\t0\t4\n')
    main(['-m', '--bed', str(bed), str(fasta)] + options)
    assert fasta.read_bytes() == b'>chr1\n' + masked + b'ACGT\n'


@pytest.mark.parametrize('mask, expected', [('-m', b'ANNT'), ('-M', b'AcgT')])
@pytest.mark.parametrize('headers, options', [
    ((b'1', b'chr1'), ['-e', 'lambda name: "chr" + name']),
    ((b'one chr1', b'chr1 other'), ['-f', '-e', 'lambda name: name.split()[-1]']),
])
def test_mask_uses_header_function(tmp_path, capsys, mask, expected, headers, options):
    fasta = tmp_path / 'reference.fa'
    template = b'>%s\n%s\n>%s\nTTAA\n'
    fasta.write_bytes(template % (headers[0], b'ACGT', headers[1]))
    main(options + [str(fasta), 'chr1:2-3'])
    assert capsys.readouterr().out.splitlines()[-1] == 'CG'

    main(options + [mask, str(fasta), 'chr1:2-3'])
    assert fasta.read_bytes() == template % (headers[0], expected, headers[1])


@pytest.mark.parametrize('records, region, expected', [
    (['HLA-A*01:02'], 'HLA-A*01:02', '>HLA-A*01:02\nACGTACGT\n'),
    (['HLA-A*01:02'], 'HLA-A*01:02:1-4', '>HLA-A*01:02:1-4\nACGT\n'),
    (['a:b:c'], 'a:b:c', '>a:b:c\nACGTACGT\n'),
    (['a:b:c'], 'a:b:c:1-4', '>a:b:c:1-4\nACGT\n'),
    (['chr1:1-4'], 'chr1:1-4', '>chr1:1-4\nACGTACGT\n'),
    (['a', 'a:b'], 'a:b', '>a:b\nTTTTGGGG\n'),
    (['chr1', 'chr1:1-4'], 'chr1:1-4', '>chr1:1-4\nACGT\n'),
])
def test_region_with_colon_in_record_name(tmp_path, capsys, records, region, expected):
    fasta = tmp_path / 'reference.fa'
    sequences = ['ACGTACGT', 'TTTTGGGG']
    text = ''.join('>%s\n%s\n' % item for item in zip(records, sequences))
    fasta.write_bytes(text.encode())

    main([str(fasta), region])

    assert capsys.readouterr().out == expected


def test_all_records_are_fetched_by_whole_name(tmp_path, capsys):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGTACGT\n>chr1:1-4\nTTTT\n')

    main([str(fasta)])

    assert capsys.readouterr().out == '>chr1\nACGTACGT\n>chr1:1-4\nTTTT\n'


def test_mask_record_with_colon_in_name(tmp_path):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>HLA-A*01:02\nACGT\n')

    main(['-M', str(fasta), 'HLA-A*01:02'])

    assert fasta.read_bytes() == b'>HLA-A*01:02\nacgt\n'


@pytest.mark.parametrize('region, name, start, end', [
    ('chr1:1,001-1,010', 'chr1', 1000, 1010),
    ('chr1:1,234,567-2,345,678', 'chr1', 1234566, 2345678),
    ('chr1:999-1,010', 'chr1', 998, 1010),
    ('HLA-A*01:02:1,001-1,010', 'HLA-A*01:02', 1000, 1010),
])
def test_region_with_thousands_separators(region, name, start, end):
    assert ucsc_split(region) == (name, start, end)


def test_fetch_region_with_thousands_separators(tmp_path, capsys):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\n' + b'A' * 1000 + b'CCGGT' + b'A' * 1000 + b'\n')

    main([str(fasta), 'chr1:1,001-1,005'])

    assert capsys.readouterr().out == '>chr1:1001-1005\nCCGGT\n'


def test_mask_region_with_thousands_separators(tmp_path):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\n' + b'A' * 2000 + b'\n')

    main(['-m', str(fasta), 'chr1:1,001-1,005'])

    assert fasta.read_bytes() == b'>chr1\n' + b'A' * 1000 + b'N' * 5 + b'A' * 995 + b'\n'


@pytest.mark.parametrize('region', [
    'chr1:text',
    'chr1:1-abc',
    'chr1:abc-4',
    'chr1:1-2-3',
    'chr1:',
    'chr1:-7-',
    'chr1:exon',
    'HLA-A*01:text',
    'HLA-A*01:02:text',
    'chr1:0-5',
    'HLA-A*01:02:0-4',
])
def test_ucsc_split_preserves_unparsed_colon_region(region):
    assert ucsc_split(region) == (region, None, None)


@pytest.mark.parametrize('region', [
    'chr1:text',
    'chr1:1-abc',
    'chr1:abc-4',
    'chr1:1-2-3',
    'chr1:',
    'chr1:-7-',
    'chr1:exon',
    'HLA-A*01:02:text',
    'chr1:0-5',
    'chr1:0-0',
    'HLA-A*01:02:0-4',
])
@pytest.mark.parametrize('options', [
    [],
    ['--lazy'],
    ['--auto-strand'],
    ['-i', 'bed'],
])
def test_invalid_region_raises(tmp_path, region, options):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGTACGT\n>HLA-A*01:02\nTTTTGGGG\n')

    with pytest.raises(FetchError) as exc_info:
        main(options + [str(fasta), region])

    assert str(exc_info.value) == "Invalid region '{0}'.\n".format(region)


@pytest.mark.parametrize('region', [
    'chr1:text',
    'chr1:1-abc',
    'chr1:abc-4',
    'chr1:1-2-3',
    'chr1:',
    'HLA-A*01:02:text',
    'chr1:0-5',
])
@pytest.mark.parametrize('mask_option', ['-m', '-M'])
def test_invalid_region_mask_leaves_fasta_unchanged(tmp_path, region, mask_option):
    fasta = tmp_path / 'reference.fa'
    original = b'>chr1\nACGTACGT\n>HLA-A*01:02\nTTTTGGGG\n'
    fasta.write_bytes(original)

    with pytest.raises(FetchError) as exc_info:
        main([mask_option, str(fasta), region])

    assert str(exc_info.value) == "Invalid region '{0}'.\n".format(region)
    assert fasta.read_bytes() == original


@pytest.mark.parametrize('unknown_name, expected_warning', [
    ('chrUn:text', 'chrUn:text'),
    ('HLA-A*01:text', 'HLA-A*01:text'),
    ('HLA-A*01:99', 'HLA-A*01'),
])
@pytest.mark.parametrize('options, expected, masked', [
    ([], ['>chr1', 'ACGT'], None),
    (['-m'], [], b'NNNN'),
    (['-M'], [], b'acgt'),
])
def test_unknown_colon_name_warns_instead_of_raising(tmp_path, capsys, unknown_name, expected_warning, options, expected, masked):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGT\n>HLA-A*01:02\nTTTT\n')

    main(options + [str(fasta), 'chr1', unknown_name])

    captured = capsys.readouterr()
    assert captured.out.splitlines() == expected
    assert captured.err == 'warning: {0} not found in file\n'.format(expected_warning)
    if masked:
        assert fasta.read_bytes() == b'>chr1\n%s\n>HLA-A*01:02\nTTTT\n' % masked


@pytest.mark.parametrize('region, expected', [
    ('chr1:7', ('chr1', 6, None)),
    ('chr1:7-', ('chr1', 6, None)),
    ('chr1:1,007', ('chr1', 1006, None)),
    ('chr1:-7', ('chr1', None, 7)),
    ('HLA-A*01:02:7', ('HLA-A*01:02', 6, None)),
    ('HLA-A*01:02', ('HLA-A*01', 1, None)),
    ('chr1:0', ('chr1', None, None)),
])
def test_ucsc_split_open_ended_region(region, expected):
    assert ucsc_split(region) == expected


@pytest.mark.parametrize('region, expected', [
    ('chr1:0', '>chr1\nACGTACGTTT\n'),
    ('chr1:1', '>chr1:1-10\nACGTACGTTT\n'),
    ('chr1:7', '>chr1:7-10\nGTTT\n'),
    ('chr1:7-', '>chr1:7-10\nGTTT\n'),
    ('chr1:10', '>chr1:10-10\nT\n'),
    ('chr1:-3', '>chr1:1-3\nACG\n'),
])
def test_fetch_open_ended_region(tmp_path, capsys, region, expected):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGTACGTTT\n')

    main([str(fasta), region])

    assert capsys.readouterr().out == expected


@pytest.mark.parametrize('region, match', [
    ('chr1:11', 'start coordinate 11 outside of chr1'),
    ('chr1:11-', 'start coordinate 11 outside of chr1'),
    ('chr1:99', 'start coordinate 99 outside of chr1'),
    ('chr1:-99', 'end coordinate 99 outside of chr1'),
])
@pytest.mark.parametrize('extra_args', [[], ['--auto-strand']])
def test_fetch_open_ended_region_out_of_bounds(tmp_path, region, match, extra_args):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGTACGTTT\n')

    with pytest.raises(FetchError, match=match):
        main(extra_args + [str(fasta), region])


def test_fetch_open_ended_region_empty_record(tmp_path):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>empty\n\n')

    with pytest.raises(FetchError):
        main([str(fasta), 'empty:1'])


@pytest.mark.parametrize('region, extra_args, expected', [
    ('chr1:7', ['--auto-strand'], '>chr1:7-10\nGTTT\n'),
    ('chr1:7-', ['--auto-strand'], '>chr1:7-10\nGTTT\n'),
    ('chr1:-3', ['--auto-strand'], '>chr1:1-3\nACG\n'),
    ('chr1:11', ['--lazy'], '>chr1:11-11\n'),
    ('chr1:11', ['--auto-strand', '--lazy'], '>chr1:11-11\n'),
    ('chr1:99', ['--auto-strand', '--lazy'], '>chr1:99-99\n'),
    ('chr1:-99', ['--lazy'], '>chr1:1-10\nACGTACGTTT\n'),
])
def test_fetch_open_ended_region_auto_strand_and_lazy(tmp_path, capsys, region, extra_args, expected):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGTACGTTT\n')

    main(extra_args + [str(fasta), region])

    assert capsys.readouterr().out == expected


@pytest.mark.parametrize('region, expected', [
    ('chr1:1', b'NNNNNNNNNN'),
    ('chr1:7', b'ACGTACNNNN'),
    ('chr1:-3', b'NNNTACGTTT'),
])
def test_mask_open_ended_region(tmp_path, region, expected):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>chr1\nACGTACGTTT\n')

    main(['-m', str(fasta), region])

    assert fasta.read_bytes() == b'>chr1\n' + expected + b'\n'


def test_record_name_wins_over_open_ended_region(tmp_path, capsys):
    fasta = tmp_path / 'reference.fa'
    fasta.write_bytes(b'>HLA\nACGT\n>HLA:02\nTTTT\n')

    main([str(fasta), 'HLA:02'])

    assert capsys.readouterr().out == '>HLA:02\nTTTT\n'
