#!/usr/bin/env python

import argparse
import gzip
import os
import sys
import re
from pyfaidx import Fasta, wrap_sequence, FetchError, ucsc_split, bed_split, get_valid_filename
from collections import defaultdict
from operator import itemgetter
from heapq import nlargest
from itertools import repeat

def detect_fasta_newline(filepath):
    """Detect the newline style used in a FASTA file by reading the first non-header line."""
    opener = gzip.open if os.fsdecode(filepath).lower().endswith(('.gz', '.bgz')) else open
    with opener(filepath, 'rb') as f:
        for line in f:
            if not line.startswith(b'>'):
                if line.endswith(b'\r\n'):
                    return '\r\n'
                elif line.endswith(b'\n'):
                    return '\n'
                elif line.endswith(b'\r'):
                    return '\r'
    return '\n'  # fallback

def warn_not_found(name):
    sys.stderr.write("warning: {name} not found in file\n".format(name=name))


def name_filter(args):
    """Return the function that selects record names for --regex and --invert-match."""
    search = re.compile(args.regex).search
    if args.invert_match:
        return lambda name: not search(name)
    return search


def write_sequence(args):
    root, ext = os.path.splitext(args.fasta)
    if ext.lower() in ('.gz', '.bgz'):
        _, ext = os.path.splitext(root)  # split files are not compressed
    if ext:
        ext = ext[1:]  # remove the dot from extension

    filt_function = name_filter(args)

    fasta = Fasta(args.fasta, default_seq=args.default_seq, key_function=eval(args.header_function), strict_bounds=not args.lazy, split_char=args.delimiter, filt_function=filt_function, read_long_names=args.long_names, rebuild=not args.no_rebuild, duplicate_action=args.duplicates_action)

    regions_to_fetch, split_function = split_regions(args, fasta)
    if not regions_to_fetch:
        regions_to_fetch = fasta.keys()
        split_function = lambda name: (name, None, None)

    header = False
    newline = None
    for region in regions_to_fetch:
        name, start, end = split_function(region)
        # allow the split_funtion to return None to signify input we should skip
        if name == None:
            continue
        if name not in fasta:
            warn_not_found(name)
            continue
        fetch_start, fetch_end = start, end
        reverse_complement = False
        open_ended_start = start is not None and end is None
        if (args.auto_strand and not args.bed and
                start is not None and end is not None and start >= end):
            # ucsc_split subtracts one from the start of a closed interval.
            fetch_start, fetch_end = end - 1, start + 1
            reverse_complement = True
        elif (start is None) != (end is None):
            # chr1:100 runs to the end of the record, chr1:-100 from its start
            start = 0 if start is None else start
            end = len(fasta[name]) if end is None else end
            fetch_start, fetch_end = start, end
        if args.size_range:
            if start is not None and end is not None:
                sequence_len = fetch_end - fetch_start
            else:
                sequence_len = len(fasta[name])
            if args.size_range[0] > sequence_len or args.size_range[1] < sequence_len:
                continue
        if args.no_output and args.transform:
            continue
        if args.split_files:  # open output file based on sequence name
            filename = '.'.join(str(e) for e in (name, start, end, ext) if e)
            filename = get_valid_filename(filename)
            if os.path.exists(filename) and os.path.samefile(filename, args.fasta):
                raise ValueError("Split output %r would overwrite the input FASTA." % filename)
            outfile = open(filename, 'w', encoding='utf-8')
        elif args.out:
            outfile = args.out
        else:
            outfile = sys.stdout
        try:
            if (open_ended_start and not args.lazy and
                    fetch_start >= len(fasta[name]) and
                    args.transform not in ('bed', 'chromsizes')):
                raise FetchError(
                    "Requested start coordinate {0:n} outside of {1}.\n".format(
                        fetch_start + 1, name))
            if args.transform:
                if args.transform == 'nucleotide' and (args.split_files or not header):
                    outfile.write("name\tstart\tend\tA\tT\tC\tG\tN\tothers\n")
                    header = True
                outfile.write(transform_sequence(args, fasta, name, fetch_start, fetch_end,
                                                 reverse_complement))
            else:
                if newline is None and not args.no_output:
                    newline = detect_fasta_newline(args.fasta)
                for line in fetch_sequence(args, fasta, name, fetch_start, fetch_end,
                                           reverse_complement, newline=newline):
                    outfile.write(line)
        except FetchError as e:
            raise FetchError(str(e) + " Try setting --lazy.\n")
        if args.split_files:
            outfile.close()
    fasta.__exit__()


def fetch_sequence(args, fasta, name, start=None, end=None, reverse_complement=False, newline=None):
    line_len = fasta.faidx.index[name].lenc
    sequence = fasta[name][start:end]
    if reverse_complement:
        sequence = -sequence
    if args.complement:
        sequence = sequence.complement
    if args.reverse:
        sequence = sequence.reverse
    if args.no_output:
        return
    if newline is None:
        newline = detect_fasta_newline(args.fasta)
    if newline == os.linesep:
        newline = '\n'  # the text mode output translates it to os.linesep
    if args.no_names:
        pass
    else:
        if args.long_names:
            yield ''.join(['>', fasta[name].long_name, newline])
        elif start is not None and end is not None and not args.no_coords:
            yield ''.join(['>', sequence.fancy_name, newline])
        else:
            yield ''.join(['>', sequence.name, newline])
    for line in wrap_sequence(line_len, sequence.seq, newline=newline):
        yield line


def mask_sequence(args):
    with Fasta(args.fasta, mutable=True, key_function=eval(args.header_function),
               read_long_names=args.long_names, split_char=args.delimiter,
               filt_function=name_filter(args),
               duplicate_action=args.duplicates_action) as fasta:
        regions_to_fetch, split_function = split_regions(args, fasta)

        for region in regions_to_fetch:
            rname, start, end = split_function(region)
            if rname is None:
                continue
            if rname not in fasta:
                warn_not_found(rname)
                continue
            if args.mask_with_default_seq:
                if start is not None and end is not None:
                    span = end - start
                elif start is None and end is None:
                    span = len(fasta[rname])
                else:
                    span = len(fasta[rname][start:end])
                if span > 0:
                    fasta[rname][start:end] = span * (args.default_seq or 'N')
            elif args.mask_by_case:
                fasta[rname][start:end] = str(fasta[rname][start:end]).lower()


def split_regions(args, fasta):
    def split_name_or_region(region):
        name, start, end = ucsc_split(region)
        # a record name wins unless the region is also a closed interval of a record
        if region in fasta and (start is None or end is None or name not in fasta):
            return (region, None, None)
        if name == region and start is None and end is None and ':' in region:
            prefix, _ = region.rsplit(':', 1)
            if prefix in fasta:
                raise FetchError("Invalid region '{0}'.\n".format(region))
        return (name, start, end)

    if args.bed:
        regions_to_fetch = args.bed
        split_function = bed_split
    else:
        regions_to_fetch = args.regions
        split_function = split_name_or_region
    return (regions_to_fetch, split_function)


def transform_sequence(args, fasta, name, start=None, end=None, reverse_complement=False):
      # first handle case where the output does not require sequence retrieval   
    if args.no_output:
        return
    elif args.transform in ('bed', 'chromsizes'):
        # Match sequence slicing without materializing a chromosome of Ns.
        start, end, _ = slice(start, end).indices(len(fasta[name]))
        if args.transform == 'bed':
            return '{name}\t{start}\t{end}\n'.format(name=name, start=start, end=end)
        return '{name}\t{length}\n'.format(name=name, length=max(0, end - start))
    s = fasta[name][start:end]
    if reverse_complement:
        s = -s
    if args.complement:
        s = s.complement
    if args.reverse:
        s = s.reverse
    if args.transform == 'nucleotide':
        ss = str(s).upper()
        nucs = defaultdict(int)
        nucs.update([(c, ss.count(c)) for c in sorted(set(ss))])
        A = nucs.pop('A', 0)
        T = nucs.pop('T', 0)
        C = nucs.pop('C', 0)
        G = nucs.pop('G', 0)
        N = nucs.pop('N', 0)
        # If there are other nucleotides, we will report them as well
        # Set others to 0 if no other nucleotides are present
        if not nucs:
            others = 0
        else:
            others = '|'.join([':'.join((k, str(v))) for k, v in nucs.items()])
        # Return the nucleotide counts in a tab-separated format
        return '{sname}\t{sstart}\t{send}\t{A}\t{T}\t{C}\t{G}\t{N}\t{others}\n'.format(sname=s.name, sstart=s.start, send=s.end, **locals())
    elif args.transform == 'transposed':
        return '{name}\t{start}\t{end}\t{seq}\n'.format(name=s.name, start=s.start, end=s.end, seq=str(s))



def main(ext_args=None):
    from pyfaidx import __version__
    parser = argparse.ArgumentParser(description="Fetch sequences from FASTA. If no regions are specified, all entries in the input file are returned. Input FASTA file must be consistently line-wrapped, and line wrapping of output is based on input line lengths.",
                                     epilog="Please cite: Shirley MD, Ma Z, Pedersen BS, Wheelan SJ. (2015) Efficient \"pythonic\" access to FASTA files using pyfaidx. PeerJ PrePrints 3:e1196 https://dx.doi.org/10.7287/peerj.preprints.970v1")
    parser.add_argument('fasta', type=str, help='FASTA file')
    parser.add_argument('regions', type=str, nargs='*', help="space separated regions of sequence to fetch e.g. chr1:1-1000, chr1:1000 (to the end) or chr1:-1000 (from the start)")
    _input = parser.add_argument_group('input options')
    output = parser.add_argument_group('output options')
    header = parser.add_argument_group('header options')
    _input.add_argument('-b', '--bed', type=argparse.FileType('r'), help="bed file of regions (zero-based start coordinate)")
    output.add_argument('-o', '--out', type=argparse.FileType('w', encoding='utf-8'), help="output file name (default: stdout)")
    output.add_argument('-i', '--transform', type=str, choices=('bed', 'chromsizes', 'nucleotide', 'transposed'), help="transform the requested regions into another format. default: %(default)s")
    output.add_argument('-c', '--complement', action="store_true", default=False, help="complement the sequence. default: %(default)s")
    output.add_argument('-r', '--reverse', action="store_true", default=False, help="reverse the sequence. default: %(default)s")
    output.add_argument('-y', '--auto-strand', action="store_true", default=False, help="reverse complement the sequence when start > end coordinate. default: %(default)s")
    output.add_argument('-a', '--size-range', type=parse_size_range, default=None, help='selected sequences are in the size range [low, high]. example: 1,1000 default: %(default)s')
    names = header.add_mutually_exclusive_group()
    names.add_argument('-n', '--no-names', action="store_true", default=False, help="omit sequence names from output. default: %(default)s")
    names.add_argument('-f', '--long-names', action="store_true", default=False, help="output full (long) names from the input fasta headers. default: headers are truncated after the first whitespace")
    header.add_argument('-t', '--no-coords', action="store_true", default=False, help="omit coordinates (e.g. chr:start-end) from output headers. default: %(default)s")
    output.add_argument('-x', '--split-files', action="store_true", default=False, help="write each region to a separate file (names are derived from regions)")
    output.add_argument('-l', '--lazy', action="store_true", default=False, help="fill in --default-seq for missing ranges. default: %(default)s")
    output.add_argument('-s', '--default-seq', type=check_seq_length, default=None, help='default base for missing positions and masking. default: %(default)s')
    header.add_argument('-d', '--delimiter', type=str, default=None, help='delimiter for splitting names to multiple values (duplicate names will be discarded). default: %(default)s')
    header.add_argument('-e', '--header-function', type=str, default='lambda x: x.split()[0]', help='python function to modify header lines e.g: "lambda x: x.split("|")[0]". default: %(default)s')
    header.add_argument('-u', '--duplicates-action', type=str, default="stop", choices=("stop", "first", "last", "longest", "shortest"), help='entry to take when duplicate sequence names are encountered. default: %(default)s')
    matcher = parser.add_argument_group('matching arguments')
    matcher.add_argument('-g', '--regex', type=str, default='.*', help='selected sequences are those matching regular expression. default: %(default)s')
    matcher.add_argument('-v', '--invert-match', action="store_true", default=False, help="selected sequences are those not matching 'regions' argument. default: %(default)s")
    masking = output.add_mutually_exclusive_group()
    masking.add_argument('-m', '--mask-with-default-seq', action="store_true", default=False, help="mask the FASTA file using --default-seq (N when omitted). default: %(default)s")
    masking.add_argument('-M', '--mask-by-case', action="store_true", default=False, help="mask the FASTA file by changing to lowercase. default: %(default)s")
    output.add_argument('--no-output', action="store_true", default=False, help="do not output any sequence. default: %(default)s")
    parser.add_argument('--no-rebuild', action="store_true", default=False, help="do not rebuild the .fai index even if it is out of date. default: %(default)s")
    parser.add_argument('--version', action="version", version=__version__, help="print pyfaidx version number")
    # print help usage if no arguments are supplied
    if len(sys.argv)==1 and not ext_args:
        parser.print_help()
        sys.exit(1)
    elif ext_args:
        args = parser.parse_args(ext_args)
    else:
        args = parser.parse_args()
        
    if args.auto_strand:
        if args.complement:
            sys.stderr.write("--auto-strand and --complement are both set. Are you sure this is what you want?\n")
        if args.reverse:
            sys.stderr.write("--auto-strand and --reverse are both set. Are you sure this is what you want?\n")

    if args.mask_with_default_seq or args.mask_by_case:
        mask_sequence(args)
    else:
        write_sequence(args)
   

def check_seq_length(value):
    if value is None:
        pass # default value
    elif len(value) != 1:
        # user is passing a single character
        raise argparse.ArgumentTypeError("--default-seq value must be a single character!")
    return value

def parse_size_range(value):
    """ Size range argument should be in the form start,end and is end-inclusive. """
    if value is None:
        return value
    try:
        start, end = value.replace(' ', '').replace('\t', '').split(',')
    except (TypeError, ValueError, IndexError):
        raise ValueError
    return (int(start), int(end))


if __name__ == "__main__":
    main()
