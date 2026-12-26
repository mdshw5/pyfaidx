import os
import pytest
from pyfaidx import FastaVariant, Fasta

path = os.path.dirname(__file__)
os.chdir(path)

@pytest.fixture
def remove_index():
    yield
    try:
        os.remove('data/chr22.fasta.fai')
    except EnvironmentError:
        pass  # some tests may delete this file

def test_fetch_variant(remove_index):
    try:
        import pysam
        fasta = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', hom=True, het=True, as_raw=True)
        assert fasta['22'][32330458:32330462] == 'CAGG'  # het
        assert fasta['22'][32352282:32352286] == 'CAGC'  # hom
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")

def test_fetch_hom_variant(remove_index):
    try:
        import pysam
        fasta = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', hom=True, het=False, as_raw=True)
        assert fasta['22'][32330458:32330462] == 'CGGG'  # het
        assert fasta['22'][32352282:32352286] == 'CAGC'  # hom
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")

def test_fetch_het_variant(remove_index):
    try:
        import pysam
        fasta = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', hom=False, het=True, as_raw=True)
        assert fasta['22'][32330458:32330462] == 'CAGG'  # het
        assert fasta['22'][32352282:32352286] == 'CGGC'  # hom
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")

def test_fetch_chr_not_in_vcf(remove_index):
    try:
        import pysam
        fasta = FastaVariant('data/chr22andfake.fasta', 'data/chr22.vcf.gz', hom=True, het=True, as_raw=True)
        assert fasta['fake'][:10] == 'ATCG' # fake is not in vcf 
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")
    
def test_all_pos(remove_index):
    try:
        import pysam
        fasta = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', hom=True, het=True, as_raw=True)
        assert fasta['22'].variant_sites == (16042793, 21833121, 29153196, 29187373, 29187448, 29194610, 29821295, 29821332, 29993842, 32330460, 32352284)
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")

def test_all_diff(remove_index):
    try:
        import pysam
        fasta = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', hom=True, het=True, as_raw=True)
        ref = Fasta('data/chr22.fasta', as_raw=True)
        print([(ref['22'][pos-1], fasta['22'][pos-1]) for pos in fasta['22'].variant_sites])
        assert all(ref['22'][pos-1] != fasta['22'][pos-1] for pos in fasta['22'].variant_sites)
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")


def test_call_filter_parameter(remove_index):
    try:
        import pysam
        # Valid call_filter
        fasta = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', call_filter='GQ > 30', hom=True, het=True, as_raw=True)
        assert hasattr(fasta, 'filter')
        assert 'GQ' in fasta.filter and '30' in fasta.filter
        # Invalid call_filter (should raise ValueError)
        with pytest.raises(ValueError):
            FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', call_filter='invalidfilter', hom=True, het=True, as_raw=True)
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")

def test_invalid_vcf_filename(remove_index):
    try:
        import pysam
        with pytest.raises((IOError, FileNotFoundError, OSError)):
            FastaVariant('data/chr22.fasta', 'data/does_not_exist.vcf.gz', hom=True, het=True, as_raw=True)
    except (ImportError, IOError):
        pytest.skip("pysam not installed.")



@pytest.fixture
def multiallelic_input(tmp_path):
    pysam = pytest.importorskip('pysam')
    pytest.importorskip('vcf')
    reference = tmp_path / 'reference.fa'
    reference.write_text('>test\nACGTTAGCCTAA\n>other\nACGT\n')
    vcf = tmp_path / 'variants.vcf'
    vcf.write_text(
        '##fileformat=VCFv4.2\n'
        '##contig=<ID=test,length=12>\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHOM\tHET\tALT1\tREF\n'
        'test\t1\t.\tA\tC,G\t.\tPASS\t.\tGT\t2/2\t0|2\t1|2\t0/0\n'
        'test\t12\t.\tA\tC,G\t.\tPASS\t.\tGT\t2|2\t2|0\t2|1\t0/0\n'
    )
    bgzf = str(vcf) + '.gz'
    pysam.tabix_compress(str(vcf), bgzf)
    pysam.tabix_index(bgzf, preset='vcf')
    return str(reference), bgzf


@pytest.mark.parametrize('sample,expected,sites', [
    ('HOM', 'G', (1, 12)), ('HET', 'G', (1, 12)),
    ('ALT1', 'C', (1, 12)), ('REF', 'A', ()),
])
def test_variant_uses_genotype_alt_allele(multiallelic_input, sample, expected, sites):
    reference, vcf = multiallelic_input
    with FastaVariant(reference, vcf, sample=sample, as_raw=True) as fasta:
        assert fasta['test'][:1] == expected
        assert fasta['test'][-1:] == expected
        assert fasta['test'].variant_sites == sites


@pytest.mark.parametrize('indels', [False, True])
def test_get_seq_reverse_complement(multiallelic_input, indels):
    reference, vcf = multiallelic_input
    # The consensus of test:1-12 is GCGTTAGCCTAG
    with FastaVariant(reference, vcf, sample='HOM', indels=indels) as fasta:
        seq = fasta.get_seq('test', 1, 5, rc=True)
        assert seq.seq == 'AACGC'
        assert (seq.start, seq.end, seq.comp) == (5, 1, True)
        assert fasta.get_seq('other', 1, 3, rc=True).seq == 'CGT'
    with FastaVariant(reference, vcf, sample='HOM', indels=indels, as_raw=True) as fasta:
        assert fasta.get_seq('test', 1, 5, rc=True) == 'AACGC'


@pytest.fixture
def missing_quality_input(tmp_path):
    pysam = pytest.importorskip('pysam')
    pytest.importorskip('vcf')
    reference = tmp_path / 'reference.fa'
    reference.write_text('>test\nAAAAAAAAAA\n')
    vcf = tmp_path / 'variants.vcf'
    vcf.write_text(
        '##fileformat=VCFv4.2\n'
        '##contig=<ID=test,length=10>\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
        'test\t1\t.\tA\tC\t.\tPASS\t.\tGT:GQ\t1/1:99\n'
        'test\t3\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t1/1:10\n'
        'test\t5\t.\tA\tT\t.\tPASS\t.\tGT:GQ\t1/1:.\n'
        'test\t7\t.\tA\tT\t.\tPASS\t.\tGT:GQ\t1/1\n'
        'test\t9\t.\tA\tT\t.\tPASS\t.\tGT\t1/1\n'
    )
    bgzf = str(vcf) + '.gz'
    pysam.tabix_compress(str(vcf), bgzf)
    pysam.tabix_index(bgzf, preset='vcf')
    return str(reference), bgzf


@pytest.mark.parametrize('indels', [False, True])
@pytest.mark.parametrize('call_filter,expected', [
    ('GQ > 30', 'CAAAAAAAAA'), ('GQ >= 10', 'CAGAAAAAAA'),
    ('GQ < 30', 'AAGAAAAAAA'), ('GQ <= 10', 'AAGAAAAAAA'),
    ('GQ == 99', 'CAAAAAAAAA'), ('GQ != 99', 'AAGATATATA'),
    ('GQ != None', 'CAGAAAAAAA'),
])
def test_call_filter_missing_value(missing_quality_input, call_filter, expected, indels):
    reference, vcf = missing_quality_input
    with FastaVariant(reference, vcf, call_filter=call_filter, indels=indels, as_raw=True) as fasta:
        assert fasta['test'][:] == expected


def test_call_filter_undefined_field(missing_quality_input):
    reference, vcf = missing_quality_input
    with FastaVariant(reference, vcf, call_filter='QG > 30', as_raw=True) as fasta:
        with pytest.raises(AttributeError):
            fasta['test'][:]


def test_variant_sites_contig_absent_from_vcf(multiallelic_input):
    reference, vcf = multiallelic_input
    with FastaVariant(reference, vcf, sample='HOM', as_raw=True) as fasta:
        assert fasta['other'][:] == 'ACGT'
        assert fasta['other'].variant_sites == ()


def test_spliced_seq_applies_variants():
    pytest.importorskip('vcf')
    pytest.importorskip('pysam')
    consensus = FastaVariant('data/chr22.fasta', 'data/chr22.vcf.gz', sample='NA06984')
    intervals = [[16042791, 16042800], [21833116, 21833125]]
    expected = ''.join(consensus.get_seq('22', s, e).seq for s, e in intervals)
    assert expected.startswith('TCGTAGGACA')
    assert consensus.get_spliced_seq('22', intervals).seq == expected
