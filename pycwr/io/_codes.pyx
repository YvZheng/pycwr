# cython: language_level=3
"""Decode strided gate codes into independent NumPy output buffers."""
from cython cimport floating, boundscheck, wraparound
from libc.stdint cimport uint64_t

# Record which special codes occur while decoding a field. Ordinary codes
# contribute zero, including values whose low byte is a special code.
cdef unsigned char _flag_bits[65536]
_flag_bits[0] = 1
_flag_bits[1] = 2
_flag_bits[2] = 4
_flag_bits[4] = 16


@boundscheck(False)
@wraparound(False)
def decode(const unsigned char[:, :] raw, const floating[::1] lut,
           floating[:, :] out, bint track_flags=False):
    """Apply a calibrated lookup table without making an integer index array."""
    cdef Py_ssize_t i, j, rows = out.shape[0], gates = out.shape[1]
    cdef const unsigned char* src
    cdef floating* dst
    cdef bint wide = lut.shape[0] == 65536
    cdef unsigned int code, present = 0
    if not gates or not rows:
        return
    if (raw.strides[1] != 1 or out.strides[1] != sizeof(floating) or
        raw.shape[0] != rows or raw.shape[1] != gates * (2 if wide else 1) or
        not wide and lut.shape[0] != 256):
        raise ValueError("Incompatible field encoding or shape")
    with nogil:
        for i in range(rows):
            src = &raw[i, 0]
            dst = &out[i, 0]
            if wide:
                for j in range(gates):
                    code = src[j * 2] | (src[j * 2 + 1] << 8)
                    dst[j] = lut[code]
                    if track_flags:
                        present |= _flag_bits[code]
            else:
                for j in range(gates):
                    code = src[j]
                    dst[j] = lut[code]
                    if track_flags:
                        present |= _flag_bits[code]
    if track_flags:
        return present


@boundscheck(False)
@wraparound(False)
def bzip2_offsets(const unsigned char[::1] data):
    """Scan the eight possible alignments of a 48-bit marker in one pass."""
    cdef uint64_t value, marker = 0x314159265359, mask = 0xffffffffffff
    cdef Py_ssize_t i, j, shift, n = data.shape[0]
    cdef signed char lookup[256]
    cdef list offsets = []
    for i in range(256):
        lookup[i] = -1
    # The first complete byte is distinct for all eight shifts.
    for i in range(8):
        lookup[(marker << i >> 40) & 255] = i
    for i in range(1, n - 5):
        shift = lookup[data[i]]
        if shift >= 0:
            value = 0
            for j in range(i - 1, i + 6):
                value = (value << 8) | data[j]
            if (value >> shift) & mask == marker:
                offsets.append(i * 8 - shift)
                if len(offsets) > 4096:
                    return None
    return offsets


@boundscheck(False)
@wraparound(False)
def bzip2_block_ends(const unsigned char[::1] data, int level):
    """Find whole bzip2 blocks, leaving the last, possibly unfinished run."""
    cdef Py_ssize_t i = 0, start, n = data.shape[0]
    cdef int count = 0, capacity
    cdef unsigned char value
    cdef list ends = []
    if not 1 <= level <= 9:
        raise ValueError("bzip2 block size must be between 1 and 9")
    capacity = 100000 * level - 19  # libbz2's limit after first-stage RLE
    while i < n:
        start = i
        value = data[i]
        i += 1
        while i < n and data[i] == value and i - start < 255:
            i += 1
        # Runs of four or more equal bytes occupy four bytes plus a count.
        count += 5 if i - start >= 4 else i - start
        if count >= capacity and i < n:
            ends.append(i)
            count = 0
    return ends
