#!/usr/bin/env python3
"""Download a (large) FASTQ.gz using parallel HTTP range requests.

ENA's FTP-over-HTTPS host supports byte ranges; a single connection is often
rate-limited, so downloading 4 chunks concurrently makes the release-validation
run practical on a GitHub runner.

Standard library only.
"""

import argparse
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor


def split_range(size, chunks):
    """Split a file into (start, end) inclusive byte ranges."""
    if chunks < 1:
        raise ValueError('chunks must be >= 1')
    chunk_size = (size + chunks - 1) // chunks
    ranges = []
    for index in range(chunks):
        start = index * chunk_size
        if start >= size:
            break
        ranges.append((start, min(size - 1, start + chunk_size - 1)))
    return ranges


def _content_length(url, timeout=120, retries=6):
    request = urllib.request.Request(url, method='HEAD')
    last_error = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return (int(response.headers['Content-Length']),
                        response.headers.get('Accept-Ranges', '').lower())
        except Exception as error:  # transient TLS/network errors on ENA
            last_error = error
            time.sleep(5 * (attempt + 1))
    raise RuntimeError('could not read Content-Length for %s: %s'
                       % (url, last_error))


def _fetch_range(url, start, end, path, retries=5, timeout=180):
    expected = end - start + 1
    for attempt in range(retries):
        try:
            request = urllib.request.Request(
                url, headers={'Range': 'bytes=%d-%d' % (start, end)})
            with urllib.request.urlopen(request, timeout=timeout) as response:
                with open(path, 'wb') as handle:
                    while True:
                        chunk = response.read(1024 * 1024)
                        if not chunk:
                            break
                        handle.write(chunk)
            if os.path.getsize(path) != expected:
                raise IOError('short range %s: %d != %d' % (
                    path, os.path.getsize(path), expected))
            return
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(5 * (attempt + 1))


def download(url, destination, chunks=4, max_bytes=None):
    size, accept_ranges = _content_length(url)
    target = min(size, int(max_bytes)) if max_bytes else size
    if (os.path.exists(destination)
            and os.path.getsize(destination) == target):
        print('%s already complete' % destination)
        return

    if target < 8 * 1024 * 1024 or accept_ranges != 'bytes':
        with urllib.request.urlopen(url, timeout=180) as response:
            with open(destination, 'wb') as handle:
                remaining = target
                while remaining > 0:
                    block = response.read(min(8 * 1024 * 1024, remaining))
                    if not block:
                        break
                    handle.write(block)
                    remaining -= len(block)
    else:
        ranges = split_range(target, chunks)
        parts = ['%s.part%d' % (destination, index)
                 for index in range(len(ranges))]
        try:
            with ThreadPoolExecutor(max_workers=len(ranges)) as pool:
                futures = [
                    pool.submit(_fetch_range, url, start, end, path)
                    for (start, end), path in zip(ranges, parts)
                ]
                for future in futures:
                    future.result()
            with open(destination, 'wb') as output:
                for part in parts:
                    with open(part, 'rb') as handle:
                        while True:
                            block = handle.read(8 * 1024 * 1024)
                            if not block:
                                break
                            output.write(block)
        finally:
            for part in parts:
                if os.path.exists(part):
                    os.remove(part)

    if os.path.getsize(destination) != target:
        raise IOError('download size mismatch for %s' % destination)
    print('downloaded %s (%d bytes)' % (destination, target))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--url', required=True)
    parser.add_argument('--dest', required=True)
    parser.add_argument('--chunks', type=int, default=4)
    parser.add_argument('--max-bytes', type=int, default=None,
                        help='download only this many leading bytes')
    args = parser.parse_args(argv)
    download(args.url, args.dest, args.chunks, args.max_bytes)
    return 0


if __name__ == '__main__':
    sys.exit(main())
