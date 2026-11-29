#!/usr/bin/env python3
"""Trim the first N reads from a (possibly truncated) gzipped FASTQ.

Used for fast validation runs where only a byte range of each ENA file is
downloaded; the gzip stream is truncated at the range boundary, so decompression
stops at the last complete record. Standard library only.
"""

import argparse
import gzip
import sys
import zlib


def trim(input_path, output_path, reads):
    decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
    buffer = b''
    record = []
    written = 0
    truncated = False
    with open(input_path, 'rb') as source, gzip.open(output_path, 'wt') as out:
        while written < reads:
            chunk = source.read(1 << 20)
            if not chunk:
                break
            try:
                data = decompressor.decompress(chunk)
            except zlib.error:
                truncated = True
                break
            buffer += data
            while b'\n' in buffer:
                line, buffer = buffer.split(b'\n', 1)
                record.append(line.decode('utf-8', errors='replace'))
                if len(record) == 4:
                    out.write('\n'.join(record) + '\n')
                    record = []
                    written += 1
                    if written >= reads:
                        break
            if decompressor.eof:
                break
    if not decompressor.eof:
        truncated = True
    return written, truncated


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--reads', type=int, required=True)
    args = parser.parse_args(argv)
    written, truncated = trim(args.input, args.output, args.reads)
    print('wrote %d reads%s' % (written,
                                ' (input truncated)' if truncated else ''))
    if written == 0:
        raise RuntimeError('no complete reads could be extracted from %s'
                           % args.input)
    return 0


if __name__ == '__main__':
    sys.exit(main())
