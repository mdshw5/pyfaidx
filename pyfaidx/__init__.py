# pylint: disable=R0913, R0914, C0301
"""
Fasta file -> Faidx -> Fasta -> FastaRecord -> Sequence
"""

import datetime
import bisect
import os
import re
import string
import struct
import sys
import shutil
import warnings
from collections import namedtuple
from itertools import islice, zip_longest
from math import ceil
from numbers import Integral
from os.path import getmtime
from tempfile import TemporaryFile
from threading import RLock

try:
    from importlib.metadata import version
except ImportError: #python < 3.8
    from importlib_metadata import version

from collections import OrderedDict

try:
    import fsspec
except ImportError:
    fsspec = None

__version__ = version("pyfaidx")

_NON_ACGT = bytes(i for i in range(128) if i not in b'ACGT')
dna_bases = re.compile(r'([ACTGNactgnYRWSKMDVHBXyrwskmdvhbx]+)')

class KeyFunctionError(ValueError):
    """Raised if the key_function argument is invalid."""


class FastaIndexingError(Exception):
    """Raised if we encounter malformed FASTA that prevents indexing."""


class IndexNotFoundError(IOError):
    """Raised if read_fai cannot open the index file."""


class VcfIndexNotFoundError(IOError):
    """Raised if vcf cannot find a tbi file."""


class FastaNotFoundError(IOError):
    """Raised if the fasta file cannot be opened."""


class FetchError(IndexError):
    """Raised if a request to fetch a FASTA sequence cannot be fulfilled."""


class BedError(ValueError):
    """Indicates a malformed BED entry."""


class RegionError(Exception):
    # This exception class is currently unused, but has been retained for
    # backwards compatibility.
    """A region error occurred."""


class UnsupportedCompressionFormat(IOError):
    """
    Raised when a FASTA file is given with a recognized but unsupported
    compression extension.
    """


class Sequence(object):
    """
    name = FASTA entry name
    seq = FASTA sequence
    start, end = coordinates of subsequence (optional)
    comp = boolean switch for complement property
    """

    def __init__(self, name='', seq='', start=None, end=None, comp=False):
        self.name = name
        self.seq = seq
        self.start = start
        self.end = end
        self.comp = comp
        assert isinstance(name, str)
        assert isinstance(seq, str)

    def __getitem__(self, n):
        """ Returns a sliced version of Sequence
        >>> x = Sequence(name='chr1', seq='ATCGTA', start=1, end=6)
        >>> x
        >chr1:1-6
        ATCGTA
        >>> x[:3]
        >chr1:1-3
        ATC
        >>> x[3:]
        >chr1:4-6
        GTA
        >>> x[1:-1]
        >chr1:2-5
        TCGT
        >>> x[::-1]
        >chr1:6-1
        ATGCTA
        >>> x[::-3]
        >chr1
        AC
        >>> x = Sequence(name='chr1', seq='ATCGTA', start=0, end=6)
        >>> x
        >chr1:0-6
        ATCGTA
        >>> x[:3]
        >chr1:0-3
        ATC
        >>> x[3:]
        >chr1:3-6
        GTA
        >>> x[1:-1]
        >chr1:1-5
        TCGT
        >>> x[::-1]
        >chr1:6-0
        ATGCTA
        >>> x[::-3]
        >chr1
        AC
        >>> x[-2]
        >chr1:4-5
        T
        """
        if self.start is None or self.end is None or len(self.seq) == 0:
            correction_factor = 0
        elif len(
                self.seq
        ) == abs(self.end - self.start) + 1:  # determine coordinate system
            one_based = True
            correction_factor = -1
        elif len(self.seq) == abs(self.end - self.start):
            one_based = False
            correction_factor = 0
        elif len(self.seq) != abs(self.end - self.start):
            raise ValueError(
                "Coordinates (Sequence.start=%s and Sequence.end=%s) imply a different length than Sequence.seq (len=%s). Did you modify Sequence.seq?"
                % (self.start, self.end, len(self.seq)))

        if isinstance(n, slice):
            slice_start, slice_stop, slice_step = n.indices(len(self))
            if self.start is None or self.end is None:  # there should never be self.start != self.end == None
                start = None
                end = None
                return self.__class__(self.name, self.seq[n], start, end,
                                      self.comp)
            self_end, self_start = (self.end, self.start)
            if abs(slice_step) > 1:
                start = None
                end = None
            elif slice_step == -1:  # flip the coordinates when we reverse
                direction = -1 if self_start > self_end else 1
                start = self_start + direction * (slice_start + 1 + correction_factor)
                end = self_start + direction * (slice_stop + 1)
            else:
                # Adjust coordinates based on the original orientation.
                # If start > end, the sequence is in reverse orientation and
                # coordinate math must decrement.
                if self_start is not None and self_end is not None and self_start > self_end:
                    start = self_start - slice_start
                    end = self_start - slice_stop - correction_factor
                else:
                    start = self_start + slice_start
                    end = self_start + slice_stop + correction_factor
            return self.__class__(self.name, self.seq[n], start, end,
                                  self.comp)
        elif isinstance(n, Integral):
            n = int(n)
            if n < 0:
                n = len(self) + n
            if not 0 <= n < len(self):
                raise IndexError('String index out of range')
            return self[n:n + 1]

    def __str__(self):
        return self.seq

    def __neg__(self):
        """ Returns the reverse compliment of sequence
        >>> x = Sequence(name='chr1', seq='ATCGTA', start=1, end=6)
        >>> x
        >chr1:1-6
        ATCGTA
        >>> y = -x
        >>> y
        >chr1:6-1 (complement)
        TACGAT
        >>> -y
        >chr1:1-6
        ATCGTA
        """
        return self[::-1].complement

    def __repr__(self):
        return '\n'.join([''.join(['>', self.fancy_name]), self.seq])

    def __len__(self):
        """
        >>> len(Sequence('chr1', 'ACT'))
        3
        """
        return len(self.seq)

    def __eq__(self, other):
        """
        >>> Sequence('chr1', 'ACT') == 'ACT'
        True
        """
        return str(self) == str(other)

    @property
    def fancy_name(self):
        """ Return the fancy name for the sequence, including start, end, and complementation.
        >>> x = Sequence(name='chr1', seq='ATCGTA', start=1, end=6, comp=True)
        >>> x.fancy_name
        'chr1:1-6 (complement)'
        """
        name = self.name
        if self.start is not None and self.end is not None:
            name = ':'.join([name, '-'.join([str(self.start), str(self.end)])])
        if self.comp:
            name += ' (complement)'
        return name

    @property
    def long_name(self):
        """ DEPRECATED: Use fancy_name instead.
        Return the fancy name for the sequence, including start, end, and complementation.
        #>>> x = Sequence(name='chr1', seq='ATCGTA', start=1, end=6, comp=True)
        #>>> x.long_name
        'chr1:1-6 (complement)'
        """
        msg = "The `Sequence.long_name` property is deprecated, and will be removed in future versions. Please use `Sequence.fancy_name` instead."
        warnings.warn(msg, DeprecationWarning, stacklevel=2)
        return self.fancy_name

    @property
    def complement(self):
        """ Returns the compliment of self.
        >>> x = Sequence(name='chr1', seq='ATCGTA')
        >>> x.complement
        >chr1 (complement)
        TAGCAT
        """
        comp = self.__class__(
            self.name, complement(self.seq), start=self.start, end=self.end)
        comp.comp = False if self.comp else True
        return comp

    @property
    def reverse(self):
        """ Returns the reverse of self.
        >>> x = Sequence(name='chr1', seq='ATCGTA')
        >>> x.reverse
        >chr1
        ATGCTA
        """
        return self[::-1]

    @property
    def orientation(self):
        """ get the orientation forward=1, reverse=-1
        >>> x = Sequence(name='chr1', seq='ATCGTA', start=1, end=6)
        >>> x.orientation
        1
        >>> x.complement.orientation is None
        True
        >>> x[::-1].orientation is None
        True
        >>> x = -x
        >>> x.orientation
        -1
        """
        if self.start is None or self.end is None:
            return None
        if self.start < self.end and not self.comp:
            return 1
        elif self.start > self.end and self.comp:
            return -1
        else:
            return None

    @property
    def gc(self):
        """ Return the GC content of seq as a float
        >>> x = Sequence(name='chr1', seq='ATCGTA')
        >>> y = round(x.gc, 2)
        >>> y == 0.33
        True
        """
        g = self.seq.count('G')
        g += self.seq.count('g')
        c = self.seq.count('C')
        c += self.seq.count('c')
        return (g + c) / len(self.seq)
    
    @property
    def gc_strict(self):
        """ Return the GC content of seq as a float, ignoring non ACGT characters
        >>> x = Sequence(name='chr1', seq='NMRATCGTA')
        >>> y = round(x.gc_strict, 2)
        >>> y == 0.33
        True
        """
        seq = self.seq.upper().encode('ascii', 'ignore')
        bases = seq.translate(None, _NON_ACGT)
        return (bases.count(b'G') + bases.count(b'C')) / len(bases)

    @property
    def gc_iupac(self):
        """ Return the GC content of seq as a float, accounting for IUPAC ambiguity 
        >>> x = Sequence(name='chr1', seq='NMRATCGTA')
        >>> y = round(x.gc_iupac, 2)
        >>> y == 0.39
        True
        """
        # Limit temporary copies when scanning a whole chromosome.
        block_size = 8192
        seq = self.seq
        if type(seq) is str:
            if len(seq) > block_size:
                blocks = (seq[i:i + block_size].upper()
                          for i in range(0, len(seq), block_size))
            else:
                blocks = (seq.upper(),)
        else:
            # A str subclass can override upper(), slicing, or count().
            blocks = (str.__str__(seq.upper()),)

        full = two_thirds = half = one_third = zero = 0
        for block in blocks:
            gc = block.count('G') + block.count('C')
            at = block.count('A') + block.count('T')
            n = block.count('N')
            full += gc
            half += n
            zero += at
            if gc + at + n == len(block):
                continue

            full += block.count('S')
            two_thirds += block.count('B') + block.count('V')
            half += (block.count('M') + block.count('R') +
                     block.count('Y') + block.count('K'))
            one_third += block.count('H') + block.count('D')
            zero += block.count('W')

        total = full + two_thirds + half + one_third + zero
        return (full + two_thirds * (2 / 3) + half * 0.5 + one_third / 3) / total


class IndexRecord(
        namedtuple('IndexRecord',
                   ['rlen', 'offset', 'lenc', 'lenb', 'bend', 'prev_bend'])):
    __slots__ = ()

    def __getitem__(self, key):
        """ Get an attribute by name or index 
        >>> x = IndexRecord(rlen=100, offset=0, lenc=50, lenb=50, bend=100, prev_bend=None)
        >>> x['rlen']
        100
        >>> x[0]
        100
        >>> x[1]
        0
        >>> x[2]
        50
        >>> x[3]
        50
        >>> x[4]
        100
        >>> x[5]
        
        """
        if type(key) == str:
            return getattr(self, key)
        return tuple.__getitem__(self, key)

    def __str__(self):
        """ Returns a string representation of the index record
        >>> x = IndexRecord(rlen=100, offset=0, lenc=50, lenb=50, bend=100, prev_bend=None)
        >>> str(x)
        '100\\t0\\t50\\t50'
        """
        return "{rlen:d}\t{offset:d}\t{lenc:d}\t{lenb:d}".format(
            **self._asdict())

    def __len__(self):
        return self.rlen


class BgzfBlock(namedtuple('BgzfBlock', ['cstart', 'clen', 'ustart', 'ulen'])):

    __slots__ = ()

    def __getitem__(self, key):
        if type(key) == str:
            return getattr(self, key)
        return tuple.__getitem__(self, key)

    def as_bytes(self):
        return struct.pack('<QQ', self.cstart, self.ustart)

    def __lt__(self, other):
        """Compare BgzfBlock ustart to an integer, or to another BgzfBlock by ustart."""
        if isinstance(other, BgzfBlock):
            return self.ustart < other.ustart
        elif isinstance(other, (int, float)):
            return self.ustart < other
        return NotImplemented

    def __gt__(self, other):
        """Compare BgzfBlock ustart to an integer, or to another BgzfBlock by ustart."""
        if isinstance(other, BgzfBlock):
            return self.ustart > other.ustart
        elif isinstance(other, (int, float)):
            return self.ustart > other
        return NotImplemented

    def __len__(self):
        return self.ulen

    @property
    def empty(self):
        """Check for the EOF marker, which is an empty BGZF block.
        https://github.com/biopython/biopython/blob/master/Bio/bgzf.py#L171"""
        if self.ulen == 0:
            return True
        else:
            return False
	            

class Faidx(object):
    """ A python implementation of samtools faidx FASTA indexing """

    def __init__(self,
                 filename,
                 indexname=None,
                 default_seq=None,
                 key_function=lambda x: x,
                 as_raw=False,
                 strict_bounds=False,
                 read_ahead=None,
                 mutable=False,
                 split_char=None,
                 duplicate_action="stop",
                 filt_function=lambda x: True,
                 one_based_attributes=True,
                 read_long_names=False,
                 sequence_always_upper=False,
                 rebuild=True,
                 build_index=True,
                 gzi_indexname=None):
        """
        filename: name of fasta file or fsspec.core.OpenFile instance
        indexname: name of index file or fsspec.core.OpenFile instance
        key_function: optional callback function which should return a unique
          key for the self.index dictionary when given rname.
        as_raw: optional parameter to specify whether to return sequences as a
          Sequence() object or as a raw string.
          Default: False (i.e. return a Sequence() object).
        strict_bounds: if True, will raise FetchError if the requested region
          is outside the bounds of the sequence.
        read_ahead: number of bases to read ahead when fetching a sequence.
        mutable: if True, the Faidx object will be mutable, allowing
            modification of the FASTA file in place. This is not supported
            for BGZF files, and will raise an UnsupportedCompressionFormat
            exception if the file is compressed.
        split_char: if not None, the keys will be split on this character
        duplicate_action: how to handle duplicate keys in the index. Options are:
            "stop" (default): raise ValueError if a duplicate key is found
            "first": keep the first occurrence of the key
            "last": keep the last occurrence of the key
            "longest": keep the longest sequence for the key
            "shortest": keep the shortest sequence for the key
            "drop": drop the duplicate key
        filt_function: a function that filters the keys returned by key_function.
            The function should take a single argument (the key) and return
            True if the key should be included, or False if it should be excluded.
        one_based_attributes: if True, the start and end attributes of the
            Sequence object will be one-based (i.e. start=1, end=length).
        read_long_names: if True, the index will use the full sequence name
            (including any whitespace) as the key. If False, the sequence name
            will be split on whitespace and the first part will be used as the key.
        sequence_always_upper: if True, the sequence will always be returned
            in uppercase, regardless of the case in the FASTA file.
        rebuild: if True, the index will be rebuilt if it is stale or does not exist.
        build_index: if True, the index will be built if it does not exist or is stale.
        gzi_indexname: for BGZF/GZ FASTA, name of .gzi file or fsspec.core.OpenFile instance
        """

        if fsspec and isinstance(filename, fsspec.core.OpenFile):
            self.filename = filename.path
            assert getattr(filename, 'mode', 'rb') == 'rb'
            assert getattr(filename, 'compression', None) is None  # restriction could potentially be lifted for BGZF
            try:
                self.file = filename.open()
            except IOError:
                raise FastaNotFoundError("Cannot read FASTA from OpenFile %s" % filename)
            self._fs = filename.fs

        elif isinstance(filename, str) or hasattr(filename, '__fspath__'):
            self.filename = str(filename)
            try:
                self.file = open(filename, 'r+b' if mutable else 'rb')
            except IOError:
                raise FastaNotFoundError("Cannot read FASTA from file %s" % filename)
            self._fs = None

        else:
            raise TypeError("filename expected str, os.PathLike or fsspec.OpenFile, got: %r" % filename)

        if fsspec and isinstance(indexname, fsspec.core.OpenFile):
            self.indexname = indexname.path
            self._fai_fs = indexname.fs
            
        elif isinstance(indexname, str) or hasattr(indexname, '__fspath__'):
            self.indexname = str(indexname)
            self._fai_fs = None 
            
        elif indexname is None:
            self.indexname = self.filename + '.fai'
            self._fai_fs = self._fs
            
        else:
            raise TypeError("indexname expected NoneType, str, os.PathLike or fsspec.OpenFile, got: %r" % indexname)
        
        if self.filename.lower().endswith(('.bgz', '.gz')):
            if fsspec and isinstance(gzi_indexname, fsspec.core.OpenFile):
                self.gzi_indexname = gzi_indexname.path
                self._gzi_fs = gzi_indexname.fs
            elif isinstance(gzi_indexname, str) or hasattr(gzi_indexname, '__fspath__'):
                self.gzi_indexname = str(gzi_indexname)
                self._gzi_fs = None
            elif gzi_indexname is None:
                self.gzi_indexname = self.filename + '.gzi'
                self._gzi_fs = self._fs
            else:
                raise TypeError("gzi_indexname expected NoneType, str, os.PathLike or fsspec.OpenFile, got: %r" % gzi_indexname)
            # Only try to import Bio if we actually need the bgzf reader.
            try:
                from Bio import bgzf
                from Bio import __version__ as bgzf_version
                from packaging.version import Version
                if Version(bgzf_version) < Version('1.73'):
                    raise ImportError
            except ImportError:
                raise ImportError(
                    "BioPython >= 1.73 must be installed to read block gzip files.")
            else:
                self._bgzf = True
                try:
                    # mutable mode is not supported for bzgf anyways
                    self.file = bgzf.BgzfReader(fileobj=self.file, mode="rb")
                except (ValueError, IOError):
                    raise UnsupportedCompressionFormat(
                        "Compressed FASTA is only supported in BGZF format. Use "
                        "the samtools bgzip utility (instead of gzip) to "
                        "compress your FASTA. "
                        "For example: gunzip file.fa.gz; bgzip file.fa"
                    )
        elif self.filename.lower().endswith(('.bz2', '.zip')):
            raise UnsupportedCompressionFormat(
                "Compressed FASTA is only supported in BGZF format. Use "
                "bgzip to compresss your FASTA.")
        else:
            self._bgzf = False
        self.read_long_names = read_long_names
        self.key_function = key_function
        try:
            key_fn_test = self.key_function(
                "TestingReturnType of_key_function")
            if not isinstance(key_fn_test, str):
                raise KeyFunctionError(
                    "key_function argument should return a string, not {0}".
                    format(type(key_fn_test)))
        except Exception as e:
            pass
        self.filt_function = filt_function
        assert duplicate_action in ("stop", "first", "last", "longest",
                                    "shortest", "drop")
        self.duplicate_action = duplicate_action
        self.as_raw = as_raw
        self.default_seq = default_seq
        if self._bgzf:
            self.strict_bounds = True
        else:
            self.strict_bounds = strict_bounds
        self.split_char = split_char
        self.one_based_attributes = one_based_attributes
        self.sequence_always_upper = sequence_always_upper
        self.index = OrderedDict()
        self.lock = RLock()
        self.buffer = dict((('seq', None), ('name', None), ('start', None),
                            ('end', None)))
        if not read_ahead or isinstance(read_ahead, int):
            self.read_ahead = read_ahead
        elif not isinstance(read_ahead, int):
            raise ValueError("read_ahead value must be int, not {0}".format(
                type(read_ahead)))

        self.mutable = mutable
        with self.lock:  # lock around index generation so only one thread calls method

            # Check if .fai index exists
            if self._fai_fs is None:
                index_exists = os.path.exists(self.indexname)
            else:
                index_exists = self._fai_fs.exists(self.indexname)

            if index_exists:
                f_mtime = getmtime_fsspec(self.filename, self._fs)
                i_mtime = getmtime_fsspec(self.indexname, self._fai_fs)
                if f_mtime is None or i_mtime is None:
                    warnings.warn("for fsspec: %s assuming index is current" % type(self._fs).__name__)
                    index_is_stale = False
                else:
                    index_is_stale = f_mtime > i_mtime
            else:
                index_is_stale = False

            # If BGZF and .gzi is missing, force rebuild of .fai before .gzi
            if self._bgzf:
                if self._gzi_fs is None:
                    gzi_exists = os.path.exists(self.gzi_indexname)
                else:
                    gzi_exists = self._gzi_fs.exists(self.gzi_indexname)
            else:
                gzi_exists = False
            if self._bgzf and build_index and not gzi_exists:
                # Always rebuild .fai if .gzi is missing for BGZF
                try:
                    self.build_index()
                except FastaIndexingError:
                    self.file.close()
                    raise
                # After .fai is rebuilt, continue to build .gzi below
                index_exists = True
                index_is_stale = False

            # Usual .fai build logic
            if (
                build_index
                and (not index_exists or (index_is_stale and rebuild))
            ):
                try:
                    self.build_index()
                except FastaIndexingError:
                    self.file.close()
                    raise

            # BGZF: handle .gzi index
            if self._bgzf:
                if self._gzi_fs is None:
                    gzi_exists = os.path.exists(self.gzi_indexname)
                else:
                    gzi_exists = self._gzi_fs.exists(self.gzi_indexname)
                gzi_is_stale = False
                if gzi_exists:
                    f_mtime = getmtime_fsspec(self.filename, self._fs)
                    gzi_mtime = getmtime_fsspec(self.gzi_indexname, self._gzi_fs)
                    # As with .fai, assume the index is current if a timestamp is unavailable.
                    gzi_is_stale = (f_mtime is not None and gzi_mtime is not None
                                    and gzi_mtime < f_mtime)
                if gzi_exists and not gzi_is_stale:
                    self.read_gzi()
                elif gzi_exists and (not build_index or not rebuild):
                    warnings.warn("BGZF Index file {0} is older than FASTA file {1}.".format(self.gzi_indexname, self.filename), RuntimeWarning)
                    self.read_gzi()
                elif build_index:
                    self.build_gzi()
                    self.write_gzi()
                else:
                    self.file.close()
                    raise IndexNotFoundError(
                        "Could not read BGZF index file %s" % self.gzi_indexname)

            try:
                try:
                    self.read_fai()
                except UnicodeDecodeError:
                    # Older versions wrote the index in the encoding of the
                    # locale, which is not UTF-8 on most Windows systems.
                    self.index.clear()
                    self.read_fai(encoding=None)
            except Exception:
                self.file.close()
                raise

            if index_is_stale and not rebuild:
                warnings.warn(
                    "Index file {0} is older than FASTA file {1}.".format(
                        self.indexname, self.filename
                    ), RuntimeWarning
                )

    def __contains__(self, region):
        if not self.buffer['name']:
            return False
        name, start, end = region
        if self.buffer['name'] == name and self.buffer['start'] <= start and self.buffer['end'] >= end:
            return True
        else:
            return False

    def __repr__(self):
        return 'Faidx("%s")' % (self.filename)

    def _index_as_string(self):
        """ Returns the string representation of the index as iterable """
        for k, v in self.index.items():
          yield '{k}\t{v}\n'.format(k=k, v=str(v))

    def read_fai(self, encoding='utf-8'):
        try:
            with self._open_fai(mode='r', encoding=encoding) as index:
                prev_bend = 0
                drop_keys = []
                for line in index:
                    line = line.rstrip()
                    rname, rlen, offset, lenc, lenb = line.split('\t')
                    rlen, offset, lenc, lenb = map(int,
                                                   (rlen, offset, lenc, lenb))
                    newlines = int(ceil(rlen / lenc) * (lenb - lenc)) if lenc else 0
                    bend = offset + newlines + rlen
                    rec = IndexRecord(rlen, offset, lenc, lenb, bend,
                                      prev_bend)
                    if self.read_long_names and self._bgzf:
                        rname = self._long_name_from_bgzf(rec)
                    elif self.read_long_names:
                        rname = self._long_name_from_index_record(rec)
                    if self.split_char:
                        rname = filter(self.filt_function,
                                       self.key_function(rname).split(
                                           self.split_char))
                    else:
                        # filter must act on an iterable
                        rname = filter(self.filt_function,
                                       [self.key_function(rname)])
                    for key in rname:  # mdshw5/pyfaidx/issues/64
                        if key in self.index:
                            if self.duplicate_action == "stop":
                                raise ValueError('Duplicate key "%s"' % key)
                            elif self.duplicate_action == "first":
                                continue
                            elif self.duplicate_action == "last":
                                self.index[key] = rec
                            elif self.duplicate_action == "longest":
                                if len(rec) > len(self.index[key]):
                                    self.index[key] = rec
                            elif self.duplicate_action == "shortest":
                                if len(rec) < len(self.index[key]):
                                    self.index[key] = rec
                            elif self.duplicate_action == "drop":
                                if key not in drop_keys:
                                    drop_keys.append(key)
                        else:
                            self.index[key] = rec
                    prev_bend = bend
            for dup in drop_keys:
                self.index.pop(dup, None)
        except IOError:
            raise IndexNotFoundError(
                "Could not read index file %s" % self.indexname)

    def build_index(self):
        assert self.file.tell() == 0
        try:
            with Rewind(self.file) as fastafile:
                with TemporaryFile(mode='w+', encoding='utf-8') as indexfile:
                    rname = None  # reference sequence name
                    offset = 0  # binary offset of end of current line
                    rlen = 0  # reference character length
                    blen = 0  # binary line length (includes newline)
                    clen = 0  # character line length
                    bad_lines = []  # lines > || < than blen
                    thisoffset = offset
                    valid_entry = False
                    lastline = None
                    for i, line in enumerate(fastafile):
                        line_blen = len(line)
                        line = line.decode()
                        line_clen = len(line.rstrip('\n\r'))
                        lastline = i
                        if rname is None and line[0] != '>':
                            # before the first record, skip comment lines
                            # (the original FASTA convention) and blank lines
                            if line[0] == ';' or not line.strip():
                                offset += line_blen
                                continue
                            raise FastaIndexingError(
                                "Unexpected text before the first sequence "
                                "definition line in %s at line %d. Check that "
                                "sequence definition lines start with '>' and "
                                "comment lines with ';'." % (self.filename, i + 1))
                        # write an index line
                        if line[0] == '>':
                            valid_entry = check_bad_lines(
                                rname, bad_lines, i - 1, blen)
                            if valid_entry and rname is not None:
                                indexfile.write(
                                    "{0}\t{1:d}\t{2:d}\t{3:d}\t{4:d}\n".format(
                                        rname, rlen, thisoffset, clen, blen))
                            elif not valid_entry:
                                raise FastaIndexingError(
                                    "Line length of fasta"
                                    " file is not "
                                    "consistent! "
                                    "Inconsistent line found in >{0} at "
                                    "line {1:n}.".format(
                                        rname, bad_lines[0][0] + 1))
                            blen = 0
                            rlen = 0
                            clen = 0
                            bad_lines = []
                            try:  # must catch empty deflines (actually these might be okay: https://github.com/samtools/htslib/pull/258)
                                rname = line.rstrip('\n\r')[1:].split()[
                                    0]  # duplicates are detected with read_fai
                            except IndexError:
                                raise FastaIndexingError(
                                    "Bad sequence name %s at line %s." %
                                    (line.rstrip('\n\r'), str(i)))
                            offset += line_blen
                            thisoffset = offset
                        else:  # check line and advance offset
                            full_blen = line_blen
                            if not blen:
                                blen = line_blen
                            else:
                                # Compare character lengths using the
                                # newline length of the first line, so
                                # that a line with a different newline
                                # (or none) cannot hide a different
                                # number of bases behind the same byte
                                # length, e.g. "ACG\r\n" followed by
                                # "ACGT\n" or a blank "\r\n" line.
                                full_blen = line_clen + blen - clen
                                if (line_clen
                                        and line.endswith('\n')
                                        and line_blen != full_blen):
                                    # A terminated sequence line with a
                                    # different newline shifts following
                                    # offsets (or makes bend overrun into
                                    # the next record), so reject it even
                                    # if it is the last line.
                                    full_blen = blen + 1
                            if not clen:
                                clen = line_clen
                            # only one short line should be allowed
                            # before we hit the next header, and it
                            # should be the last line in the entry
                            if full_blen != blen or line_clen == 0:
                                recorded_blen = (
                                    1 if line_clen == 0 else full_blen)
                                bad_lines.append((i, recorded_blen))
                            offset += line_blen
                            rlen += line_clen
                    
                    # check that we find at least 1 valid FASTA record
                    if not valid_entry:
                        raise FastaIndexingError(
                            "The FASTA file %s does not contain a valid sequence. "
                            "Check that sequence definition lines start with '>'." % self.filename)

                    # write the final index line, if there is one.
                    if lastline is not None:
                        valid_entry = check_bad_lines(
                            rname, bad_lines, lastline, blen
                        )  # advance index since we're at the end of the file
                        if valid_entry:
                            indexfile.write(
                                "{0:s}\t{1:d}\t{2:d}\t{3:d}\t{4:d}\n".format(
                                    rname, rlen, thisoffset, clen, blen))
                        else:
                            raise FastaIndexingError(
                                "Line length of fasta"
                                " file is not "
                                "consistent! "
                                "Inconsistent line found in >{0} at "
                                "line {1:n}.".format(rname,
                                                     bad_lines[0][0] + 1))

                    indexfile.seek(0)
                    with self._open_fai(mode='w') as target:
                        shutil.copyfileobj(indexfile, target)
        except (IOError, FastaIndexingError) as e:
            if isinstance(e, IOError):
                raise IOError(
                    "%s may not be writable. Please use Fasta(rebuild=False), Faidx(rebuild=False) or faidx --no-rebuild."
                    % self.indexname)
            elif isinstance(e, FastaIndexingError):
                raise e
                
    def build_gzi(self):
        """ Build the htslib .gzi index format """
        from Bio import bgzf
        if self._fs is None:
            file_ctx = open(self.filename, 'rb')
        else:
            file_ctx = self._fs.open(self.filename, 'rb')
        with file_ctx as bgzf_file:
            self.gzi_index = []
            for i, values in enumerate(bgzf.BgzfBlocks(bgzf_file)):
                self.gzi_index.append(BgzfBlock(*values))
        # htslib expects the last block to be an empty block, which is the EOF marker, 
        # and discards it from the index before writing it to disk.
        eof = self.gzi_index.pop()
        if not eof.empty:
            raise IOError("BGZF EOF marker not found. File %s is not a valid BGZF file." % self.filename)

    def write_gzi(self):
        """ Write the on disk format for the htslib .gzi index
        https://github.com/samtools/htslib/issues/473
        See note about file format in 
        https://github.com/samtools/htslib/blob/d677f345fe35d451587319ca38ac611862a46e1b/bgzf.c#L2382-L2384
        """
        with self._open_gzi('wb') as bzi_file:
            bzi_file.write(struct.pack('<Q', len(self.gzi_index) - 1))
            # htslib discards the first block which has cstart=0, ustart=0, and ulen=0.
            # https://github.com/samtools/htslib/blob/d677f345fe35d451587319ca38ac611862a46e1b/bgzf.c#L2401
            for block in self.gzi_index[1:]:
                bzi_file.write(block.as_bytes())

    def read_gzi(self):
        """ Read the on disk format for the htslib .gzi index
        https://github.com/samtools/htslib/issues/473"""
        from ctypes import c_uint64, sizeof
        with self._open_gzi('rb') as bzi_file:
            number_of_blocks = struct.unpack('<Q', bzi_file.read(sizeof(c_uint64)))[0]
            # htslib discards the first block which has cstart=0, ustart=0, and ulen=0.
            self.gzi_index = [BgzfBlock(0, None, 0, None)]
            for i in range(number_of_blocks):
                cstart, ustart = struct.unpack('<QQ', bzi_file.read(sizeof(c_uint64) * 2))
                if cstart == '' or ustart == '':
                    raise IndexError("Unexpected end of .gzi file. ")
                else:
                    self.gzi_index.append(BgzfBlock(cstart, None, ustart, None))

    def write_fai(self):
        with self.lock:
            with self._open_fai(mode='w') as outfile:
                for line in self._index_as_string():
                    outfile.write(line)

    def _open_fai(self, mode, encoding='utf-8'):
        if self._fai_fs:
            return self._fai_fs.open(self.indexname, mode=mode, encoding=encoding)
        else:
            return open(self.indexname, mode=mode, encoding=encoding)

    def _open_gzi(self, mode):
        if self._gzi_fs:
            return self._gzi_fs.open(self.gzi_indexname, mode=mode)
        else:
            return open(self.gzi_indexname, mode=mode)

    def from_buffer(self, start, end):
        i_start = start - self.buffer['start']  # want [0, 1) coordinates from [1, 1] coordinates
        i_end = end - self.buffer['start'] + 1
        # a negative stop would count from the end of the buffer
        return self.buffer['seq'][i_start:max(i_start, i_end)]

    def fill_buffer(self, name, start, end):
        with self.lock:
            try:
                seq = self.from_file(name, start, end)
                self.buffer['seq'] = seq
                self.buffer['start'] = start
                self.buffer['end'] = end
                self.buffer['name'] = name
            except FetchError:
                pass

    def fetch(self, name, start, end):
        # Keep the cache lookup, refill and slice in the same critical section.
        with self.lock:
            if self.read_ahead and not (name, start, end) in self:
                self.fill_buffer(name, start, end + self.read_ahead)

            if (name, start, end) in self:
                seq = self.from_buffer(start, end)
            else:
                seq = self.from_file(name, start, end)

        return self.format_seq(seq, name, start, end)

    def from_file(self, rname, start, end, internals=False):
        """ Fetch the sequence ``[start:end]`` from ``rname`` using 1-based coordinates
        1. Count newlines before start
        2. Count newlines to end
        3. Difference of 1 and 2 is number of newlines in [start:end]
        4. Seek to start position, taking newlines into account
        5. Read to end position, return sequence
        """
        assert start == int(start)
        assert end == int(end)
        try:
            i = self.index[rname]
        except KeyError:
            raise FetchError("Requested rname {0} does not exist! "
                             "Please check your FASTA file.".format(rname))
        start0 = start - 1  # make coordinates [0,1)
        if start0 < 0:
            raise FetchError(
                "Requested start coordinate must be greater than 1.")
        seq_len = end - start0

        # Calculate offset (https://github.com/samtools/htslib/blob/20238f354894775ed22156cdd077bc0d544fa933/faidx.c#L398)
        newlines_before = int(
            (start0 - 1) / i.lenc) if start0 > 0 and i.lenc else 0
        newlines_to_end = int(end / i.lenc) if i.lenc else 0
        newlines_inside = newlines_to_end - newlines_before
        newline_blen = i.lenb - i.lenc
        seq_blen = (newlines_inside * newline_blen) + seq_len
        bstart = i.offset + (newlines_before * newline_blen) + start0
        if seq_blen < 0 and self.strict_bounds:
            raise FetchError("Requested coordinates start={0:n} end={1:n} are "
                             "invalid.\n".format(start, end))
        elif end > i.rlen and self.strict_bounds:
            if self._bgzf:
                raise FetchError("Requested end coordinate {0:n} outside of {1}. "
                                 "strict_bounds=False is incompatible with BGZF compressed files."
                                 "\n".format(end, rname))
            raise FetchError("Requested end coordinate {0:n} outside of {1}. "
                             "\n".format(end, rname))

        with self.lock:
            # If the requested sequence exceeds len(FastaRecord), return as much as possible
            if bstart + seq_blen > i.bend and not self.strict_bounds:
                seq_blen = i.bend - bstart
            # Otherwise it should be safe to read the sequence
            if seq_blen > 0:
                if self._bgzf:
                    self.file.seek(self._bgzf_virtual_offset(bstart))
                else:
                    self.file.seek(bstart)
                seq = self.file.read(seq_blen).decode()
            # If the requested sequence is negative, we will pad the empty string with default_seq.
            # This was changed to support #155 with strict_bounds=True.
            elif seq_blen <= 0:
                seq = ''

        if not internals:
            return seq.replace('\n', '').replace('\r', '')
        else:
            return (seq, locals())

    def format_seq(self, seq, rname, start, end):
        start0 = start - 1
        if len(
                seq
        ) < end - start0 and self.default_seq:  # Pad missing positions with default_seq
            pad_len = end - start0 - len(seq)
            seq = ''.join([seq, pad_len * self.default_seq])
        else:  # Return less than requested range
            end = start0 + len(seq)

        if self.sequence_always_upper:
            seq = seq.upper()

        if not self.one_based_attributes:
            start = start0

        if self.as_raw:
            return seq
        else:
            return Sequence(
                name=rname, start=int(start), end=int(end), seq=seq)

    def to_file(self, rname, start, end, seq):
        """ Write sequence in region from start-end, overwriting current
        contents of the FASTA file. """
        if not self.mutable:
            raise IOError(
                "Write attempted for immutable Faidx instance. Set mutable=True to modify original FASTA."
            )
        elif self.mutable and self._fs:
            raise NotImplementedError(
                "Writing to mutable instances is not implemented for fsspec objects."
            )
        if isinstance(seq, Sequence):
            seq = str(seq)
        file_seq, internals = self.from_file(rname, start, end, internals=True)

        with self.lock:
            line_breaks = file_seq.splitlines(keepends=True)
            sequence_length = sum(len(line.rstrip('\r\n')) for line in line_breaks)
            if len(seq) != sequence_length:
                raise IOError(
                    "Specified replacement sequence needs to have the same length as original."
                )
            else:
                if '\r\n' in file_seq:
                    newline_char = '\r\n'
                elif '\r' in file_seq:
                    newline_char = '\r'
                else:
                    newline_char = '\n'
                self.file.seek(internals['bstart'])
                if internals['newlines_inside'] == 0:
                    self.file.write(seq.encode())
                else:
                    lines = file_seq.split(newline_char)
                    offset = 0
                    replacement = []
                    for line in lines:
                        replacement.append(seq[offset:offset + len(line)])
                        offset += len(line)
                    self.file.write(newline_char.join(replacement).encode())
                self.file.flush()
                # A different name may refer to the same sequence via split_char.
                self.buffer['name'] = None

    def get_long_name(self, rname):
        """ Return the full sequence defline and description. External method using the self.index """
        index_record = self.index[rname]
        with self.lock:
            if self._bgzf:
                return self._long_name_from_bgzf(index_record)
            return self._long_name_from_index_record(index_record)

    def _long_name_from_index_record(self, index_record):
        """ Return the full sequence defline and description. Internal method passing IndexRecord """
        prev_bend = index_record.prev_bend
        defline_end = index_record.offset
        self.file.seek(prev_bend)
        return _defline_from_chunk(self.file.read(defline_end - prev_bend).decode())

    def _bgzf_virtual_offset(self, offset):
        """Return the canonical BGZF virtual offset for an uncompressed byte offset."""
        insertion_i = bisect.bisect_right(self.gzi_index, offset)
        start_block = self.gzi_index[max(0, insertion_i - 1)]
        within_block_offset = offset - start_block.ustart
        return make_virtual_offset(start_block.cstart, within_block_offset)

    def _long_name_from_bgzf(self, index_record):
        """ Return the full sequence defline and description for BGZF compressed files.
        Uses information from the .fai file to efficiently access the sequence defline. """

        offset_to_seq = index_record.offset
        prev_bend = index_record.prev_bend
        self.file.seek(self._bgzf_virtual_offset(prev_bend))
        defline_length = offset_to_seq - prev_bend
        return _defline_from_chunk(self.file.read(defline_length).decode())

    def close(self):
        self.__exit__()

    def __del__(self):
        self.__exit__()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        if hasattr(self, "file"):
            self.file.close()


class FastaRecord(object):
    __slots__ = ['name', '_fa']

    def __init__(self, name, fa):
        self.name = name
        self._fa = fa

    def __getitem__(self, n):
        """Return sequence from region [start, end)

        Coordinates are 0-based, end-exclusive."""
        try:
            if isinstance(n, slice):
                if n.step is not None and n.step < 0:
                    start, stop, step = n.indices(len(self))
                    if start <= stop:
                        return self._fa.get_seq(self.name, 1, 0)[::step]
                    return self._fa.get_seq(self.name, stop + 2, start + 1)[::step]
                start, stop, step = n.start, n.stop, n.step
                if start is None:
                    start = 0
                if stop is None:
                    stop = len(self)
                if stop < 0:
                    stop = len(self) + stop
                if start < 0:
                    start = len(self) + start
                return self._fa.get_seq(self.name, start + 1, stop)[::step]

            elif isinstance(n, Integral):
                n = int(n)
                if n < 0:
                    n = len(self) + n
                return self._fa.get_seq(self.name, n + 1, n + 1)
        except FetchError:
            raise

    def __iter__(self):
        """ Construct a line-based generator that respects the original line lengths. """
        line_len = self._fa.faidx.index[self.name].lenc
        start = 0
        while True:
            end = start + line_len
            if end < len(self):
                yield self[start:end]
            else:
                yield self[start:]
                return
            start += line_len

    def __reversed__(self):
        """ Reverse line-based generator """
        line_len = self._fa.faidx.index[self.name].lenc
        if line_len == 0:  # empty record, yield what __iter__ yields
            yield self[:]
            return
        # have to determine last line length
        last_line = len(self) % line_len
        if last_line == 0:
            last_line = line_len
        end = len(self)
        start = end - last_line
        while True:
            if start > 0:
                yield self[start:end][::-1]
            else:
                yield self[:end][::-1]
                return
            if end == len(self):  # first iteration
                end -= last_line
            else:
                end -= line_len
            start = end - line_len

    def __repr__(self):
        return 'FastaRecord("%s")' % (self.name)

    def __len__(self):
        return self._fa.faidx.index[self.name].rlen

    @property
    def unpadded_len(self):
        """ Returns the length of the contig without 5' and 3' N padding.
        Functions the same as contigNonNSize in Fasta.cpp at
        https://github.com/Illumina/hap.py/blob/master/src/c%2B%2B/lib/tools/Fasta.cpp#L284
        """
        length = len(self)
        # Both iterators yield lines starting at the end being trimmed.
        for lines in (iter(self), reversed(self)):
            if length == 0:
                return 0
            for line in lines:
                seq = str(line)
                trimmed = seq.lstrip('Nn')
                length -= len(seq) - len(trimmed)
                if trimmed:
                    break
        return length

    def __str__(self):
        return str(self[:])

    @property
    def variant_sites(self):
        if isinstance(self._fa, FastaVariant):
            return tuple(pos for pos, _ in self._fa._snp_variants(self.name, 0, len(self)))
        else:
            raise NotImplementedError(
                "variant_sites() only valid for FastaVariant.")

    @property
    def long_name(self):
        """ Read the actual defline from self._fa.faidx mdshw5/pyfaidx#54 """
        return self._fa.faidx.get_long_name(self.name)

    @property
    def __array_interface__(self):
        """ Implement numpy array interface for issue #139"""
        return {
            'shape': (len(self), ),
            'typestr': '|S1',
            'version': 3,
            'data': memoryview(str(self).encode('ascii'))
        }


class MutableFastaRecord(FastaRecord):
    def __init__(self, name, fa):
        super(MutableFastaRecord, self).__init__(name, fa)
        if self._fa.faidx._bgzf:
            raise UnsupportedCompressionFormat(
                "BGZF compressed FASTA is not supported for MutableFastaRecord. "
                "Please decompress your FASTA file.")

    def __setitem__(self, n, value):
        """Mutate sequence in region [start, end)
        to value.
        Coordinates are 0-based, end-exclusive."""
        try:
            if isinstance(n, slice):
                start, stop, step = n.start, n.stop, n.step
                if step:
                    raise IndexError("Step operator is not implemented.")
                if not start:
                    start = 0
                if stop is None:
                    stop = len(self)
                if stop < 0:
                    stop = len(self) + stop
                if start < 0:
                    start = len(self) + start
                self._fa.faidx.to_file(self.name, start + 1, stop, value)

            elif isinstance(n, Integral):
                n = int(n)
                if n < 0:
                    n = len(self) + n
                return self._fa.faidx.to_file(self.name, n + 1, n + 1, value)
        except (FetchError, IOError):
            raise


class Fasta(object):
    def __init__(self,
                 filename,
                 indexname=None,
                 default_seq=None,
                 key_function=lambda x: x,
                 as_raw=False,
                 strict_bounds=False,
                 read_ahead=None,
                 mutable=False,
                 split_char=None,
                 filt_function=lambda x: True,
                 one_based_attributes=True,
                 read_long_names=False,
                 duplicate_action="stop",
                 sequence_always_upper=False,
                 rebuild=True,
                 build_index=True,
                 gzi_indexname=None):
        """
        An object that provides a pygr compatible interface.
        filename:  name of fasta file or fsspec.core.OpenFile instance
        indexname: name of index file or fsspec.core.OpenFile instance
        gzi_indexname: for BGZF/GZ FASTA, name of .gzi file or fsspec.core.OpenFile instance
        """
        self.mutable = mutable
        self.faidx = Faidx(
            filename,
            indexname=indexname,
            gzi_indexname=gzi_indexname,
            key_function=key_function,
            as_raw=as_raw,
            default_seq=default_seq,
            strict_bounds=strict_bounds,
            read_ahead=read_ahead,
            mutable=mutable,
            split_char=split_char,
            filt_function=filt_function,
            one_based_attributes=one_based_attributes,
            read_long_names=read_long_names,
            duplicate_action=duplicate_action,
            sequence_always_upper=sequence_always_upper,
            rebuild=rebuild,
            build_index=build_index)
        
        self.filename = self.faidx.filename
        
        _record_constructor = MutableFastaRecord if self.mutable else FastaRecord
        self.records = OrderedDict([(rname, _record_constructor(rname, self)) for rname in self.faidx.index.keys()])

    def __contains__(self, rname):
        """Return True if genome contains record."""
        return rname in self.faidx.index

    def __getitem__(self, rname):
        """Return a chromosome by its name, or its numerical index."""
        if isinstance(rname, int):
            num_records = len(self.records)
            if rname < -num_records or rname >= num_records:
                raise IndexError("Index {0} out of range for {1}.".format(
                    rname, self.filename))
            keys, position = self.records.keys(), rname
            if rname < 0:
                keys, position = reversed(keys), -rname - 1
            rname = next(islice(keys, position, None))
        if not isinstance(rname, str):
            raise TypeError("Record name must be a string, not {0}.".format(
                type(rname).__name__))
        try:
            return self.records[rname]
        except KeyError:
            raise KeyError("{0} not in {1}.".format(rname, self.filename))

    def __repr__(self):
        return 'Fasta("%s")' % (self.filename)

    def __iter__(self):
        return iter(self.records.values())

    def __len__(self):
        """Return the cumulative length of all FastaRecords in self.records."""
        return sum(len(record) for record in self)

    def get_seq(self, name, start, end, rc=False):
        """Return a sequence by record name and interval [start, end].

        Coordinates are 1-based, closed interval.
        If rc is set, reverse complement will be returned.
        """
        # Get sequence from real genome object and save result.
        seq = self.faidx.fetch(name, start, end)
        if rc:
            if self.faidx.as_raw:
                return complement(seq[::-1])
            return -seq
        else:
            return seq

    def get_spliced_seq(self, name, intervals, rc=False):
        """Return a sequence by record name and list of intervals

        Interval list is an iterable of [start, end].
        Coordinates are 1-based, end-exclusive.
        If rc is set, reverse complement will be returned.
        """
        if name not in self.faidx.index:
            raise FetchError("Requested rname {0} does not exist! "
                             "Please check your FASTA file.".format(name))
        # Get sequence for all intervals
        chunks = [self.get_seq(name, s, e) for s, e in intervals]
        if self.faidx.as_raw:
            seq = "".join(chunks)
            return complement(seq[::-1]) if rc else seq
        # reverce complement
        if rc:
            seq = "".join([(-chunk).seq for chunk in chunks[::-1]])
        else:
            seq = "".join([chunk.seq for chunk in chunks])

        # Sequence coordinate validation wont work since
        # len(Sequence.seq) != end - start
        return Sequence(name=name, seq=seq, start=None, end=None)

    def keys(self):
        return self.records.keys()

    def values(self):
        return self.records.values()

    def items(self):
        return self.records.items()

    def close(self):
        self.__exit__()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.faidx.__exit__(*args)


class FastaVariant(Fasta):
    """ Return consensus sequence from FASTA and VCF inputs
    """
    expr = set(('>', '<', '=', '!'))

    def __init__(self,
                 filename,
                 vcf_file,
                 sample=None,
                 het=True,
                 hom=True,
                 call_filter=None,
                 indels=False,
                 **kwargs):
        super(FastaVariant, self).__init__(filename, **kwargs)
        try:
            import vcf
        except ImportError:
            raise ImportError("PyVCF3 must be installed for FastaVariant.")
        if call_filter is not None:
            try:
                key, expr, value = call_filter.split()  # 'GQ > 30'
            except IndexError:
                raise ValueError(
                    "call_filter must be a string in the format 'XX <>!= NN'")
            assert all([x in self.expr for x in list(expr)])
            assert all([x in string.ascii_uppercase for x in list(key)])
            assert all([x in string.printable for x in list(value)])
            self.filter = "self._call_value(sample, '{key}') {expr} {value}".format(**locals())
            if '<' in expr or '>' in expr:
                # None can't be ordered, so a missing value doesn't pass.
                self.filter = "self._call_value(sample, '{key}') is not None and {filter}".format(
                    key=key, filter=self.filter)
        else:
            self.filter = 'True'
        self._has_filter = call_filter is not None
        if os.path.exists(vcf_file):
            self.vcf = vcf.Reader(filename=vcf_file)
        else:
            raise IOError("File {0} does not exist.".format(vcf_file))
        if not os.path.exists(vcf_file + '.tbi'):
            raise VcfIndexNotFoundError("File {0} has not tabix index.".format(vcf_file))
        if sample is not None:
            self.sample = sample
        else:
            self.sample = self.vcf.samples[0]
            if len(self.vcf.samples) > 1 and sample is None:
                warnings.warn("Using sample {0} genotypes.".format(
                    self.sample), RuntimeWarning)
        if het and hom:
            self.gt_type = set((1, 2))
        elif het:
            self.gt_type = set((1, ))
        elif hom:
            self.gt_type = set((2, ))
        else:
            self.gt_type = set()
        self.indels = indels

    def __repr__(self):
        return 'FastaVariant("%s", "%s", gt="%s")' % (self.filename,
                                                      self.vcf.filename,
                                                      str(self.gt_type))

    def _call_value(self, sample, key):
        """Return a FORMAT value, or None if it is missing for this call.

        A record can leave out fields that the VCF header defines."""
        if not hasattr(sample.data, key) and key in self.vcf.formats:
            return None
        return sample[key]

    @staticmethod
    def _called_alt_index(record, sample):
        # Prefer the first ALT in VCF order among those called in GT.
        # '*' marks a base missing due to an upstream deletion, not a base to write.
        called = (int(allele) for allele in sample.gt_alleles if allele not in (None, '0'))
        return min((i for i in called if record.ALT[i - 1:i] != ['*']), default=0)

    @staticmethod
    def _is_anchored_indel(ref, alt):
        """Return True for a literal insertion/deletion with a shared anchor.

        bcftools represents indels with a common first base (for example
        ``G -> GTT`` or ``TTA -> T``).  Such records can be applied even when
        their POS is the final reference position of the previous edit.
        """
        ref_upper = ref.upper()
        alt_upper = alt.upper()
        if len(ref_upper) == len(alt_upper):
            return False
        return alt_upper.startswith(ref_upper) or ref_upper.startswith(alt_upper)

    def _has_called_snp_with_symbolic_alt(self, record):
        """Can ignoring angle-bracket ALTs recover a called SNP at this site?"""
        if len(record.REF) != 1 or len(record.ALT) < 2:
            return False
        from vcf.model import _SV

        literals = [alt for alt in record.ALT if not isinstance(alt, _SV)]
        if not literals or len(literals) == len(record.ALT):
            return False
        # PyVCF accepts uppercase bases and '*' in an ordinary SNP record.
        bases = ('A', 'C', 'G', 'T', 'N')
        if any(alt not in bases and alt != '*' for alt in literals):
            return False
        sample = record.genotype(self.sample)
        if sample.gt_type not in self.gt_type:
            return False
        index = self._called_alt_index(record, sample)
        return 0 < index <= len(record.ALT) and record.ALT[index - 1] in bases

    def _snp_variants(self, name, start, end):
        """Yield 1-based SNP positions and alleles for a 0-based VCF query."""
        try:
            variants = self.vcf.fetch(name, start, end)
        except ValueError:
            if self.vcf._tabix is not None and name not in self.vcf._tabix.contigs:
                return
            raise

        for record in variants:
            if not record.is_snp and not self._has_called_snp_with_symbolic_alt(record):
                continue
            sample = record.genotype(self.sample)
            if sample.gt_type in self.gt_type and (
                not self._has_filter or eval(self.filter)
            ):
                allele_index = self._called_alt_index(record, sample)
                if allele_index:
                    yield record.POS, str(record.ALT[allele_index - 1])

    def _get_seq_snps(self, name, start, end):
        """Historical SNP-only consensus path used when indels are disabled."""
        seq = self.faidx.fetch(name, start, end)
        text = seq if self.faidx.as_raw else seq.seq
        window_length = end - start + 1
        try:
            # A bytearray avoids a 50M-element list of Python characters for
            # chromosome-scale queries (and the associated GC scanning).
            sequence = bytearray(text, 'latin-1')
        except UnicodeEncodeError:
            # Preserve the old behavior for unusual non-Latin-1 FASTA text.
            sequence = list(text)
            for pos, alt in self._snp_variants(name, start - 1, end):
                i = pos - start
                sequence[i:i + len(alt)] = alt
            final = ''.join(sequence[:window_length])
        else:
            for pos, alt in self._snp_variants(name, start - 1, end):
                i = pos - start
                sequence[i:i + len(alt)] = alt.encode('latin-1')
            final = (
                sequence.decode('latin-1')
                if len(sequence) == window_length
                else sequence[:window_length].decode('latin-1')
            )

        if self.faidx.as_raw:
            return final
        else:
            seq.seq = final
            return seq

    def get_seq(self, name, start, end, rc=False):
        """Return a sequence by record name and interval [start, end].
        Replace positions with polymorphism with variant.
        Coordinates are 1-based, closed interval.
        If rc is set, reverse complement will be returned.
        """
        if rc:
            seq = self.get_seq(name, start, end)
            return complement(seq[::-1]) if self.faidx.as_raw else -seq
        if not self.indels:
            return self._get_seq_snps(name, start, end)
        seq = self.faidx.fetch(name, start, end)
        reference = seq if self.faidx.as_raw else seq.seq
        window_end = start + len(reference) - 1
        parts = []
        cursor = start
        last_ref_end = None
        prev_is_insert = False
        has_indel = False
        try:
            var = self.vcf.fetch(name, start - 1, end)
            for record in var:
                sample = record.genotype(self.sample)
                if sample.gt_type in self.gt_type and (
                    not self._has_filter or eval(self.filter)
                ):
                    ref = str(record.REF)
                    allele_index = self._called_alt_index(record, sample)
                    if not allele_index:
                        continue
                    alt = str(record.ALT[allele_index - 1])
                    if not re.fullmatch(r'[ACGTRYKMSWBDHVN]+', ref, re.IGNORECASE):
                        continue
                    if not re.fullmatch(r'[ACGTRYKMSWBDHVN]+', alt, re.IGNORECASE):
                        continue

                    ref_start = record.POS
                    ref_end = record.POS + len(ref) - 1
                    if ref_end < start or ref_start > window_end:
                        continue
                    if last_ref_end is not None and ref_start <= last_ref_end:
                        # Match bcftools: an anchored indel is allowed to start
                        # exactly at the final reference position of the previous
                        # edit, unless that edit was itself an insertion.  The
                        # shared anchor base has already been emitted (or
                        # removed), so only the remaining reference bases and the
                        # inserted suffix are added here.
                        boundary_indel = (
                            ref_start == last_ref_end
                            and not prev_is_insert
                            and self._is_anchored_indel(ref, alt)
                        )
                        if not boundary_indel:
                            continue
                        right = min(ref_end, window_end)
                        if cursor <= right:
                            if len(alt) > len(ref):
                                parts.append(
                                    reference[cursor - start:right - start + 1])
                            elif len(alt) < len(ref):
                                # A deletion ALT can retain more than its
                                # anchor base; emit the portion that maps to
                                # reference positions not yet consumed.
                                alt_start = max(0, cursor - ref_start)
                                alt_end = min(
                                    len(alt), window_end - ref_start + 1)
                                if alt_start < alt_end:
                                    parts.append(alt[alt_start:alt_end])
                            cursor = right + 1
                        if len(alt) > len(ref) and ref_end <= window_end:
                            parts.append(alt[len(ref):])
                        last_ref_end = ref_end
                        prev_is_insert = len(alt) > len(ref)
                        has_indel = True
                        continue

                    last_ref_end = ref_end
                    prev_is_insert = len(alt) > len(ref)
                    left = max(ref_start, start)
                    right = min(ref_end, window_end)
                    parts.append(reference[cursor - start:left - start])
                    # Assign ALT bases left-to-right to REF positions; extra
                    # inserted bases belong to the final REF position.
                    alt_start = left - ref_start
                    alt_end = right - ref_start + 1
                    if right == ref_end:
                        alt_end = len(alt)
                    parts.append(alt[alt_start:alt_end])
                    cursor = right + 1
                    has_indel = has_indel or len(ref) != len(alt)
        except ValueError as e: # Can be raised if name is not part of tabix for vcf
            if self.vcf._tabix is not None and name not in self.vcf._tabix.contigs:
                # The chromosome name is not part of the vcf
                # The sequence returned is the same as the reference
                pass
            else:
                # This is something else
                raise e

        parts.append(reference[cursor - start:])
        final = ''.join(parts)
        if self.faidx.as_raw:
            return final
        else:
            if has_indel:
                return Sequence(name=name, seq=final, start=None, end=None)
            else:
                seq.seq = final
                return seq


def _defline_from_chunk(chunk):
    """ Return the defline, without '>', from the text between the end of the
    previous record's sequence and the start of this record's sequence. That text
    can also hold blank lines and ';' comment lines, and lines can end in CRLF. """
    return chunk.rstrip('\r\n').rsplit('\n', 1)[-1].rstrip('\r')[1:]


def wrap_sequence(n, sequence, fillvalue='', newline='\n'):
    # An unwrapped FASTA record can have a line width of millions of bases.
    # Slicing avoids one iterator slot per base, but costs more for tiny lines.
    if (type(sequence) is str and type(n) is int and n > 2
            and type(fillvalue) is str and not fillvalue):
        for start in range(0, len(sequence), n):
            yield sequence[start:start + n] + newline
        return

    args = [iter(sequence)] * n
    for line in zip_longest(fillvalue=fillvalue, *args):
        yield ''.join(line) + newline


class Rewind:
    """
    use a fileobject in a context manager and rewind it back to its original position
    """
    def __init__(self, fileobj):
        self.fileobj = fileobj
        self.origin = None

    def __enter__(self):
        self.origin = self.fileobj.tell()
        return self.fileobj

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.fileobj.seek(self.origin)
        self.origin = None


def getmtime_fsspec(path, fs):
    """get the modification time of a file in a fsspec compatible way"""
    if fs is None:
        mtime = getmtime(path)
    else:
        # getting mtime for different fsspec filesystems is currently
        # not well abstracted and leaks implementation details of
        # different filesystems.
        # See: https://github.com/fsspec/filesystem_spec/issues/526
        f_info = fs.stat(path)
        if 'mtime' in f_info:
            mtime = f_info['mtime']
        elif 'LastModified' in f_info:
            mtime = f_info['LastModified']
        elif 'updated' in f_info:
            mtime = f_info['updated']
        elif 'created' in f_info:
            mtime = f_info['created']
        else:
            return None
    if isinstance(mtime, (int, float)):
        return mtime
    elif isinstance(mtime, str):
        return datetime.datetime.fromisoformat(mtime.replace("Z", "+00:00")).timestamp()
    elif isinstance(mtime, datetime.datetime):
        return mtime.timestamp()
    else:
        return None


# To take a complement, we map each character in the first string in this pair
# to the corresponding character in the second string.
complement_map = ('ACTGNactgnYRWSKMDVHBXyrwskmdvhbx',
                  'TGACNtgacnRYWSMKHBDVXrywsmkhbdvx')
invalid_characters_set = set(
    chr(x) for x in range(256) if chr(x) not in complement_map[0])
invalid_characters_string = ''.join(invalid_characters_set)

complement_table = str.maketrans(complement_map[0], complement_map[1],
                                 invalid_characters_string)
translate_arguments = (complement_table, )


def complement(seq):
    """ Returns the complement of seq.
    >>> seq = 'ATCGTA'
    >>> complement(seq)
    'TAGCAT'
    """
    seq = str(seq)
    result = seq.translate(*translate_arguments)
    if len(result) != len(seq):
        first_invalid_position = next(
            i for i in range(len(seq)) if seq[i] in invalid_characters_set)
        raise ValueError(
            "Sequence contains non-DNA character '{0}' at position {1:n}\n".
            format(seq[first_invalid_position], first_invalid_position + 1))
    return result


def bed_split(bed_entry):
    bed_entry = bed_entry.strip()
    if not bed_entry or bed_entry.startswith("#"):
        return (None, None, None)
    fields = bed_entry.split()
    if len(fields) < 3:
        raise BedError('Malformed BED entry! {0}\n'.format(bed_entry.rstrip()))
    rname, start, end = fields[:3]
    if not rname or any(char in rname for char in ('"', "'", '&')):
        raise BedError('Malformed BED entry! {0}\n'.format(bed_entry.rstrip()))
    if not re.fullmatch(r'[0-9]+', start) or not re.fullmatch(r'[0-9]+', end):
        raise BedError('Malformed BED entry! {0}\n'.format(bed_entry.rstrip()))
    try:
        start, end = int(start), int(end)
    except ValueError:
        raise BedError('Malformed BED entry! {0}\n'.format(bed_entry.rstrip()))
    if start > end:
        raise BedError('Malformed BED entry! {0}\n'.format(bed_entry.rstrip()))
    return (rname, start, end)


def ucsc_split(region):
    try:
        rname, interval = region.rsplit(':', 1)
    except ValueError:
        rname = region
        interval = None
    try:
        # accept thousands separators (chr1:1,000-2,000) like samtools and UCSC
        start, end = interval.replace(',', '').split('-')
        start, end = (int(start) - 1, int(end))
        if start < 0:
            # coordinates are one-based, so chr1:0-5 has no valid start
            raise ValueError(interval)
    except (AttributeError, ValueError):
        start, end = open_ended_interval(interval)
        if start is None and end is None and (':' in rname or (interval or '').replace(',', '') != '0'):
            rname = region
    return (rname, start, end)


def open_ended_interval(interval):
    """ Read an interval with a single coordinate like samtools does.
    >>> open_ended_interval('1,000')
    (999, None)
    >>> open_ended_interval('1000-')
    (999, None)
    >>> open_ended_interval('-1000')
    (None, 1000)
    >>> open_ended_interval('exon1')
    (None, None)
    """
    match = re.fullmatch('(-?)([0-9]+)(-?)', (interval or '').replace(',', ''))
    if not match or (match[1] and match[3]) or int(match[2]) == 0:
        return (None, None)
    if match[1]:
        return (None, int(match[2]))
    return (int(match[2]) - 1, None)


def check_bad_lines(rname, bad_lines, i, blen=None):
    """ Find inconsistent line lengths in the middle of an
    entry. Allow blank lines between entries, and short lines
    occurring at the last line of an entry. Returns boolean
    validating the entry.
    >>> check_bad_lines('chr0', [(10, 79)], 10, 80)
    True
    >>> check_bad_lines('chr0', [(9, 79)], 10, 80)
    False
    >>> check_bad_lines('chr0', [(9, 79), (10, 1)], 10, 80)
    True
    """
    if blen is not None:
        for _, line_blen in bad_lines:
            if line_blen > blen:
                return False

    if len(bad_lines) == 0:
        return True
    elif len(bad_lines) == 1:
        if bad_lines[0][0] == i:  # must be last line
            return True
        else:
            return False
    elif len(bad_lines) == 2:
        if bad_lines[0][0] == i:  # must not be last line
            return False
        elif (bad_lines[1][0] == i
              and bad_lines[1][1] == 1):  # blank last line
            if bad_lines[0][0] + 1 == i:
                if blen is None:
                    if bad_lines[0][1] > 1:
                        return True
                elif 1 < bad_lines[0][1] < blen:
                    return True
        return False
    if len(bad_lines) > 2:
        return False
    raise RuntimeError("Unhandled exception during fasta indexing at entry " + rname + \
                       "Please report this issue at https://github.com/mdshw5/pyfaidx/issues " + \
                       str(bad_lines))
    
def get_valid_filename(s):
    """
    From https://github.com/django/django/blob/efc3e32d6d7fb9bb41be73b80c8607b653c1fbd6/django/utils/text.py#L222-L232
    Return the given string converted to a string that can be used for a clean
    filename. Remove leading and trailing spaces; convert other spaces to
    underscores; and remove anything that is not an alphanumeric, dash,
    underscore, or dot.
    >>> get_valid_filename("HPV16_144-1.fa")
    'HPV16_144-1.fa'
    >>> get_valid_filename("chromosome 6.fa")
    'chromosome_6.fa'
    """
    s = str(s).strip().replace(' ', '_')
    return re.sub(r'(?u)[^-\w.]', '', s)              

def make_virtual_offset(block_start_offset, within_block_offset):
    """Compute a BGZF virtual offset from block start and within block offsets.

    The BAM indexing scheme records read positions using a 64 bit
    'virtual offset', comprising in C terms:

    block_start_offset << 16 | within_block_offset

    Here block_start_offset is the file offset of the BGZF block
    start (unsigned integer using up to 64-16 = 48 bits), and
    within_block_offset within the (decompressed) block (unsigned
    16 bit integer).
    """
    if within_block_offset < 0 or within_block_offset >= 65536:
        raise ValueError(
            "Require 0 <= within_block_offset < 2**16, got %i" % within_block_offset
        )
    if block_start_offset < 0 or block_start_offset >= 281474976710656:
        raise ValueError(
            "Require 0 <= block_start_offset < 2**48, got %i" % block_start_offset
        )
    return (block_start_offset << 16) | within_block_offset

if __name__ == "__main__":
    import doctest
    doctest.testmod()
