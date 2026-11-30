"""Stream a .cloupe count matrix straight into the CSC layout the front ends use.

A .cloupe file stores its counts as CSR (features x barcodes) in three
gzip-compressed array blocks: uint64 column (barcode) indices, uint64 row
pointers and float64 values. Reading those whole and then converting them
(float64 -> int32, CSR -> CSC) briefly holds about 26 bytes per nonzero for
an 8-byte result. On the 11 mm Visium HD colon file (773M nonzeros) that is
~14 GB on top of everything else, which pushed a 32 GB laptop into swap:
46 min instead of about one.

read_counts_csc() makes two streaming passes over the compressed blocks
instead:

  1. column indices only: count the nonzeros of every barcode, which gives
     the CSC column pointers;
  2. column indices and values in lockstep: per chunk, check the values are
     non-negative integer counts, transpose the chunk (scipy, linear time)
     and scatter it into its final place in the preallocated CSC arrays.

Peak memory is the int32 result (8 bytes per nonzero) plus a few hundred MB
of chunk buffers. Rows can be dropped on the fly (the synthetic total rows).
The price is decompressing the index block twice, which the member index
below makes cheap.

Member index. Each compressed array block is BGZF-style blocked gzip (as in
htslib): a run of gzip members with a "BC" extra field, each holding a fixed
number of uncompressed bytes (65,280 = 8,160 eight-byte values in every file
seen so far), closed by BGZF's empty end-of-file member and sometimes zero
padding. The block's index-block entry points
at an uncompressed uint64 "Index" array: [bytes per member, byte offset of
each member within the block], with the last offset repeated once (Space
Ranger 4.x, .cloupe matrix format 6.x; the CRC file has 26,615 members and
26,616 offsets). Members are then decompressed in parallel threads (zlib
releases the GIL), and the next chunk is decoded while the current one is
used. An index that doesn't fit that description exactly is ignored, and
the block is decoded sequentially instead; every member's decompressed size
is checked either way.
"""

import gzip
import io
import os
import zlib
from collections import deque
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.sparse

_GZIP_MAGIC = b"\x1f\x8b"
DEFAULT_CHUNK = 1 << 23  # entries per chunk: ~64 MB per 8-byte array


class _ByteRange(io.RawIOBase):
    """Read-only file view of bytes [start, end): what one block occupies.

    GzipFile reads concatenated gzip members until its input ends, so it
    needs an input that ends where the block does, not at the end of the
    file (the next block may be gzip data too).
    """

    def __init__(self, path, start, end):
        self._f = open(path, "rb", buffering=0)
        self._f.seek(start)
        self._left = end - start

    def readable(self):
        return True

    def readinto(self, b):
        n = min(len(b), self._left)
        if n <= 0:
            return 0
        got = self._f.readinto(memoryview(b)[:n])
        self._left -= got
        return got

    def close(self):
        self._f.close()
        super().close()


def _fill(src, buf, what):
    """Read exactly len(buf) bytes from src into buf (a uint8 array)."""
    view = memoryview(buf)
    pos = 0
    while pos < len(buf):
        n = src.readinto(view[pos:])
        if not n:
            raise ValueError(f"{what}: block ended after {pos} of {len(buf)} bytes")
        pos += n


def _member_index(path, block_info, nbytes):
    """(bytes per member, member offsets) from a block's Index, or None
    when there is no index or it doesn't match the known layout."""
    ix = block_info.get("Index")
    if not ix or ix.get("CompressionType", 0) != 0 or int(ix.get("ArraySize") or 0) < 2:
        return None
    size = int(ix["ArraySize"])
    with open(path, "rb") as f:
        f.seek(int(ix["Start"]))
        raw = f.read(size * 8)
    if len(raw) != size * 8:
        return None
    idx = np.frombuffer(raw, dtype="<u8").astype(np.int64)
    member_bytes, offs = int(idx[0]), idx[1:]
    if member_bytes <= 0:
        return None
    n_members = -(-nbytes // member_bytes)
    if len(offs) == n_members + 1 and offs[-1] == offs[-2]:
        offs = offs[:-1]  # the repeated last offset
    block_len = int(block_info["End"]) - int(block_info["Start"])
    if (n_members == 0 or len(offs) != n_members or offs[0] != 0
            or np.any(np.diff(offs) <= 0) or offs[-1] >= block_len):
        return None
    return member_bytes, offs


def _is_empty_tail(data):
    """True if `data` is only empty gzip members (BGZF's end-of-file
    marker) and zero padding."""
    try:
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as gz:
            return gz.read(1) == b""
    except (OSError, EOFError, zlib.error):
        return False


def _decode_members(comp, base, offs, a, b, end, member_bytes, nbytes, buf, buf_base, what):
    """Decompress members a..b-1 from `comp` (the compressed bytes starting
    at block offset `base`; `end` = block offset where member b-1's bytes
    end) into `buf`, whose byte 0 is uncompressed byte `buf_base`.

    One-shot zlib.decompress() with the known output size is the fastest
    form, but it ignores bytes after the end of a gzip member. Each
    member's range runs exactly to the next member's offset, so only the
    last member can have any: its tail (BGZF's end-of-file member and zero
    padding) is checked separately.
    """
    mv = memoryview(comp)
    n = len(offs)
    for k in range(a, b):
        lo = int(offs[k]) - base
        hi = (int(offs[k + 1]) if k + 1 < n else end) - base
        want = min(member_bytes, nbytes - k * member_bytes)
        try:
            if k == n - 1:
                d = zlib.decompressobj(wbits=31)
                piece = d.decompress(mv[lo:hi])
                ok = d.eof and (not d.unused_data or _is_empty_tail(d.unused_data))
            else:
                piece = zlib.decompress(mv[lo:hi], wbits=31, bufsize=max(want, 1))
                ok = True
        except zlib.error:
            ok = False
        if not ok or len(piece) != want:
            raise ValueError(f"{what}: gzip member {k} is not exactly {want} bytes of data")
        o = k * member_bytes - buf_base
        buf[o:o + want] = np.frombuffer(piece, dtype=np.uint8)


def _iter_indexed(path, block_info, dt, chunk, member_bytes, offs, workers, what):
    start = int(block_info["Start"])
    block_len = int(block_info["End"]) - start
    nbytes = int(block_info["ArraySize"]) * dt.itemsize
    n = len(offs)
    per_chunk = max(1, (chunk * dt.itemsize) // member_bytes)  # members per chunk
    edges = list(range(0, n, per_chunk)) + [n]
    pool = ThreadPoolExecutor(max_workers=workers)
    f = open(path, "rb")

    def submit(a, b):
        lo = int(offs[a])
        hi = int(offs[b]) if b < n else block_len
        f.seek(start + lo)
        comp = f.read(hi - lo)
        first, last = a * member_bytes, min(b * member_bytes, nbytes)
        buf = np.empty(last - first, dtype=np.uint8)
        step = -(-(b - a) // workers)
        futs = [pool.submit(_decode_members, comp, lo, offs, k, min(k + step, b), hi,
                            member_bytes, nbytes, buf, first, what)
                for k in range(a, b, step)]
        return buf, futs

    try:
        pending = submit(edges[0], edges[1])
        for i in range(len(edges) - 1):
            # Decode the next chunk while this one is being used.
            nxt = submit(edges[i + 1], edges[i + 2]) if i + 2 < len(edges) else None
            buf, futs = pending
            for fu in futs:
                fu.result()
            pending = None
            yield buf.view(dt)
            pending = nxt
    finally:
        pool.shutdown(wait=True, cancel_futures=True)
        f.close()


def _workers():
    return max(1, min(8, (os.cpu_count() or 2) - 1))


def iter_block(path, block_info, dtype, chunk=DEFAULT_CHUNK):
    """Yield one array block (an index-block entry with Start, End and
    ArraySize) as consecutive numpy arrays of about `chunk` elements.

    Gzip-compressed blocks (real .cloupe array blocks are many concatenated
    gzip members, sometimes zero-padded) are decompressed as they are read;
    the compressed bytes are never held whole. With a usable member index
    (see the module docstring) members are decompressed in parallel and
    chunks end on member boundaries, so they may be a little shorter than
    `chunk`. A block that decompresses to fewer or more bytes than
    ArraySize x itemsize raises ValueError.
    """
    dt = np.dtype(dtype)
    count = int(block_info["ArraySize"])
    start, end = int(block_info["Start"]), int(block_info["End"])
    what = f"array block at byte {start}"
    with open(path, "rb") as f:
        f.seek(start)
        compressed = f.read(2) == _GZIP_MAGIC
    if compressed and count:
        mi = _member_index(path, block_info, count * dt.itemsize)
        if mi is not None:
            yield from _iter_indexed(path, block_info, dt, chunk, mi[0], mi[1], _workers(), what)
            return
    with io.BufferedReader(_ByteRange(path, start, end), buffer_size=1 << 20) as raw:
        src = gzip.GzipFile(fileobj=raw) if compressed else raw
        try:
            left = count
            while left:
                n = min(chunk, left)
                buf = np.empty(n * dt.itemsize, dtype=np.uint8)
                _fill(src, buf, what)
                left -= n
                yield buf.view(dt)
            if compressed and src.read(1):
                raise ValueError(f"{what}: decompresses to more than the expected "
                                 f"{count * dt.itemsize} bytes")
        finally:
            if compressed:
                src.close()


def read_block_array(path, block_info, dtype):
    """A whole array block as one numpy array."""
    parts = list(iter_block(path, block_info, dtype, chunk=max(int(block_info["ArraySize"]), 1)))
    if len(parts) == 1:
        return parts[0]
    return np.concatenate(parts) if parts else np.empty(0, dtype=dtype)


def _lockstep(a_iter, b_iter, what):
    """Pair up two chunked streams of the same length into equal-length
    pieces, whatever their own chunk boundaries."""
    a = b = None
    while True:
        if a is None or not len(a):
            a = next(a_iter, None)
        if b is None or not len(b):
            b = next(b_iter, None)
        if a is None or b is None:
            if a is not None or b is not None:
                raise ValueError(f"{what}: CSRIndices and CSRValues differ in length")
            return
        n = min(len(a), len(b))
        yield a[:n], b[:n]
        a, b = a[n:], b[n:]


def _chunk_rows(indptr, k0, k1):
    """Rows overlapping entries [k0, k1), and each one's share of them.

    Returns (r0, r1, bounds): rows r0..r1-1, with row r0+j owning chunk
    entries bounds[j]..bounds[j+1]-1 (offsets relative to k0).
    """
    r0 = int(np.searchsorted(indptr, k0, side="right")) - 1
    r1 = int(np.searchsorted(indptr, k1, side="left"))
    bounds = np.clip(indptr[r0:r1 + 1], k0, k1) - k0
    return r0, r1, bounds


def read_counts_csc(path, matrix_info, keep_rows=None, chunk=DEFAULT_CHUNK, name=None,
                    in_flight=3):
    """Read one .cloupe count matrix as scipy CSC (kept features x barcodes).

    Parameters
    ----------
    path : str
        The .cloupe file.
    matrix_info : dict
        That matrix's index-block entry (an element of Cloupe.matrices from
        a load_csr=False parse): FeatureCount, BarcodeCount and the
        CSRValues / CSRIndices / CSRPointers block entries.
    keep_rows : bool array, optional
        Which features (CSR rows) to keep; None keeps all.
    chunk : int
        Entries decoded per step.
    in_flight : int
        Chunks being placed concurrently (each holds ~25 bytes per entry
        of working memory: ~200 MB at the default chunk).
    name : str, optional
        File name for error messages.

    Returns
    -------
    (scipy.sparse.csc_matrix, int)
        int32 counts with int32 indices (int64 only if they would not fit),
        indices sorted within each column and no explicit zeros; and the
        number of explicit zeros the file stored and that were dropped.

    Raises ValueError if the values are not non-negative integers < 2^31
    (refusing rather than truncating), or if the blocks are inconsistent.
    """
    label = name or path
    n_rows = int(matrix_info["FeatureCount"])
    n_cols = int(matrix_info["BarcodeCount"])
    nnz = int(matrix_info["CSRValues"]["ArraySize"])
    if int(matrix_info["CSRIndices"]["ArraySize"]) != nnz:
        raise ValueError(f"{label}: CSRIndices and CSRValues differ in length")

    indptr = read_block_array(path, matrix_info["CSRPointers"], "<u8").astype(np.int64)
    if (len(indptr) != n_rows + 1 or indptr[0] != 0 or indptr[-1] != nnz
            or np.any(np.diff(indptr) < 0)):
        raise ValueError(f"{label}: CSRPointers is not a valid row-pointer array "
                         f"for {n_rows} rows and {nnz} entries")

    keep = np.ones(n_rows, dtype=bool) if keep_rows is None else np.asarray(keep_rows, dtype=bool)
    if keep.shape != (n_rows,):
        raise ValueError(f"keep_rows has shape {keep.shape}, expected ({n_rows},)")
    new_row = np.cumsum(keep) - 1  # kept row -> its row in the result
    n_out_rows = int(keep.sum())

    # ---- Pass 1: nonzeros per barcode (kept rows only) -> column pointers.
    col_counts = np.zeros(n_cols, dtype=np.int64)
    k0 = 0
    for raw in iter_block(path, matrix_info["CSRIndices"], "<u8", chunk):
        cols = raw.view("<i8")  # < 2^63 always; the range check catches garbage
        k1 = k0 + len(cols)
        if len(cols) and (cols.min() < 0 or cols.max() >= n_cols):
            raise ValueError(f"{label}: barcode index out of range [0, {n_cols})")
        r0, r1, bounds = _chunk_rows(indptr, k0, k1)
        rk = keep[r0:r1]
        if not rk.all():
            cols = cols[np.repeat(rk, np.diff(bounds))]
        col_counts += np.bincount(cols, minlength=n_cols)
        k0 = k1
    raw = cols = None

    total = int(col_counts.sum())
    idx_dtype = np.int32 if max(total, n_out_rows, n_cols) < 2**31 else np.int64
    out_indptr = np.zeros(n_cols + 1, dtype=idx_dtype)
    np.cumsum(col_counts, out=out_indptr[1:])
    del col_counts
    out_indices = np.empty(total, dtype=idx_dtype)
    out_data = np.empty(total, dtype=np.int32)
    fill = out_indptr[:-1].astype(np.int64)  # next free slot of each column

    # ---- Pass 2: values and indices together, scattered into place.
    # The main thread only works out, in order, where each chunk's entries
    # start in every column (a bincount); checking, transposing and
    # scattering a chunk happen in worker threads, which write disjoint
    # slots (numpy and scipy release the GIL for all of it). At most
    # `in_flight` chunks are held at once.
    not_counts = ValueError(
        f"{label}: count matrix values are not non-negative integers < 2^31; "
        "refusing to convert them to integer counts"
    )

    def place(cols, vals, rows, lengths, start):
        if not (vals.min() >= 0 and vals.max() < 2**31):  # also catches NaN
            raise not_counts
        v32 = vals.astype(np.int32)
        if not np.array_equal(v32, vals):
            raise not_counts
        del vals
        bptr = np.zeros(len(lengths) + 1, dtype=np.int32)
        np.cumsum(lengths, out=bptr[1:])
        block = scipy.sparse.csr_matrix(
            (v32, cols.astype(np.int32), bptr), shape=(len(lengths), n_cols)
        ).tocsc()  # within each column: block rows ascending
        del v32, cols
        dest = np.arange(len(block.data), dtype=np.int64)
        dest += np.repeat(start - block.indptr[:-1], np.diff(block.indptr))
        out_indices[dest] = rows[block.indices]
        out_data[dest] = block.data
        return len(block.data) - int(np.count_nonzero(block.data))

    n_zero = 0
    k0 = 0
    workers = max(1, min(in_flight, _workers()))
    pending = deque()
    pairs = _lockstep(iter_block(path, matrix_info["CSRIndices"], "<u8", chunk),
                      iter_block(path, matrix_info["CSRValues"], "<f8", chunk), label)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        try:
            for cols, vals in pairs:
                cols = cols.view("<i8")
                k1 = k0 + len(vals)
                r0, r1, bounds = _chunk_rows(indptr, k0, k1)
                k0 = k1
                lengths = np.diff(bounds)
                rk = keep[r0:r1]
                if not rk.all():
                    emask = np.repeat(rk, lengths)
                    cols, vals, lengths = cols[emask], vals[emask], lengths[rk]
                if not len(vals):
                    continue
                start = fill.copy()
                fill += np.bincount(cols, minlength=n_cols)
                pending.append(pool.submit(place, cols, vals, new_row[r0:r1][rk], lengths, start))
                del cols, vals, start
                while len(pending) >= in_flight:
                    n_zero += pending.popleft().result()
            while pending:
                n_zero += pending.popleft().result()
        finally:
            for fu in pending:
                fu.cancel()
    if not np.array_equal(fill, out_indptr[1:]):
        raise ValueError(f"{label}: count matrix blocks are inconsistent")
    del fill

    counts = scipy.sparse.csc_matrix(
        (out_data, out_indices, out_indptr), shape=(n_out_rows, n_cols), copy=False
    )
    # Rows were processed in ascending order, so every column's row indices
    # are already sorted.
    counts.has_sorted_indices = True
    if n_zero:
        counts.eliminate_zeros()
    return counts, n_zero
