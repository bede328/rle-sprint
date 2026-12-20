import os

def _encode_chunk(s, ones, ones127):
    n = len(s)
    x = int.from_bytes(s, 'little')
    d = x ^ (x >> 8)
    e = ones - (((d + ones127) >> 7) & ones)
    if e == 0:
        out = bytearray(2 * n)
        out[0::2] = s
        out[1::2] = b'1' * n
        return out
    starts = ones - (e << 8)
    if starts.bit_count() < 64:
        eb = e.to_bytes(n, 'little')
        parts = []
        pos = 0
        while pos < n:
            end = eb.find(b'\x00', pos)
            parts.append(s[pos:pos + 1])
            parts.append(str(end - pos + 1).encode())
            pos = end + 1
        return b''.join(parts)
    m2 = e & (e >> 8)
    if m2 == 0:
        total = e
    else:
        a2 = e + m2
        ind = (a2 >> 1) & ones
        if ind == 0:
            total = a2
        else:
            a = a2 + ((a2 >> 16) & (ind * 3))       # counts capped at 4
            ind = (a >> 2) & ones
            if ind == 0:
                total = a
            else:
                a = a + ((a >> 32) & (ind * 7))     # counts capped at 8
                ind = (a >> 3) & ones
                total = a if ind == 0 else a + ((a2 >> 64) & (ind * 3))  # cap 10
    mask = starts * 255
    letters = (x & mask).to_bytes(n, 'little')
    digits = ((total & mask) + starts * 49).to_bytes(n, 'little')
    template = bytearray(2 * n)
    template[0::2] = letters
    template[1::2] = digits
    res = template.translate(None, delete=b'\x00')
    if b';' in res:  # runs of 11+ : resolve exact counts
        eb = e.to_bytes(n, 'little')
        parts = res.split(b';')
        counts = []
        pos = 0
        while True:
            pos = digits.find(b';', pos)
            if pos < 0:
                break
            end = eb.find(b'\x00', pos)
            counts.append(str(end - pos + 1).encode())
            pos = end + 1
        buf = [parts[0]]
        for c, part in zip(counts, parts[1:]):
            buf.append(c)
            buf.append(part)
        res = b''.join(buf)
    return res

def _sparse(s, alphabet):
    n = len(s)
    cand = {c: bytes([c]) for c in alphabet}
    parts = []
    pos = 0
    runs = 0
    while pos < n:
        letter = s[pos]
        lb = cand.get(letter)
        if lb is None:
            return None
        nxt = n
        for c, cb in cand.items():
            if c == letter:
                continue
            idx = s.find(cb, pos + 1)
            if idx != -1 and idx < nxt:
                nxt = idx
        if s.count(lb, pos, nxt) != nxt - pos:
            return None
        parts.append(lb)
        parts.append(str(nxt - pos).encode())
        pos = nxt
        runs += 1
        if runs > 512:
            return None
    return b''.join(parts)

def encode(s):
    """Run-length encode lowercase bytes: each maximal run as letter + count.

    Fast paths (single run, sparse, periodic, no adjacent equal letters) are
    only taken after exact verification; everything else goes through the
    chunked SWAR encoder in _encode_chunk, with runs crossing a chunk
    boundary merged through the pending-run state below.
    """
    n = len(s)
    if n == 0:
        return b''
    if n >= 20000:
        step = (n // 256) | 1
        sample = s[::step]
        transitions = sum(a != b for a, b in zip(sample, sample[1:]))
        alphabet = set(sample)
        if transitions <= 16 and len(alphabet) <= 8:
            if s == s[:1] * n:
                return s[:1] + str(n).encode()
            r = _sparse(s, alphabet)
            if r is not None:
                return r
        elif len(alphabet) <= 4 and transitions < len(sample) - 6:
            # No adjacent equal letters? Verify doubles absent and alphabet complete.
            if all(bytes([c, c]) not in s for c in alphabet):
                if sum(s.count(bytes([c])) for c in alphabet) == n:
                    out = bytearray(2 * n)
                    out[0::2] = s
                    out[1::2] = b'1' * n
                    return bytes(out)
        elif transitions >= len(sample) - 6:
            # Possibly periodic with every run of length 1; verify exactly.
            p = s.find(s[:1], 1)
            if 1 < p <= 1024:
                pattern = s[:p]
                if all(pattern[i] != pattern[i - 1] for i in range(1, p)) and pattern[-1] != pattern[0]:
                    if s == (pattern * ((n + p - 1) // p))[:n]:
                        unit = bytearray(2 * p)
                        unit[0::2] = pattern
                        unit[1::2] = b'1' * p
                        return (bytes(unit) * ((n + p - 1) // p))[:2 * n]
    # 24 KiB blocks: ones/ones127 are built once and reused for every full
    # block, and a block without long runs exits the doubling count early.
    block = 24576
    if n <= block:
        ones = int.from_bytes(b'\x01' * n, 'little')
        return bytes(_encode_chunk(s, ones, ones * 127)).replace(b':', b'10')
    ones_full = int.from_bytes(b'\x01' * block, 'little')
    ones127_full = ones_full * 127
    parts = []
    pend_letter = None
    pend_count = 0
    for i in range(0, n, block):
        c = s[i:i + block]
        m = len(c)
        if m == block:
            ones, ones127 = ones_full, ones127_full
        else:
            ones = int.from_bytes(b'\x01' * m, 'little')
            ones127 = ones * 127
        out = _encode_chunk(c, ones, ones127)
        j = 1
        while j < len(out) and 48 <= out[j] <= 58:
            j += 1
        first_enc = out[1:j]
        first = 10 if first_enc == b':' else int(first_enc)
        if j == len(out):
            if pend_letter == c[:1]:
                pend_count += m
            else:
                if pend_letter is not None:
                    parts.append(pend_letter)
                    parts.append(str(pend_count).encode())
                pend_letter = c[:1]
                pend_count = m
            continue
        k = len(out) - 1
        while 48 <= out[k] <= 58:
            k -= 1
        last_enc = out[k + 1:]
        last = 10 if last_enc == b':' else int(last_enc)
        if pend_letter is not None and pend_letter == c[:1]:
            parts.append(pend_letter)
            parts.append(str(pend_count + first).encode())
        else:
            if pend_letter is not None:
                parts.append(pend_letter)
                parts.append(str(pend_count).encode())
            parts.append(c[:1])
            parts.append(str(first).encode())
        parts.append(out[j:k])
        pend_letter = c[-1:]
        pend_count = last
    if pend_letter is not None:
        parts.append(pend_letter)
        parts.append(str(pend_count).encode())
    return b''.join(parts).replace(b':', b'10')

def main():
    name = os.listdir('/input')[0]
    with open('/input/' + name, 'rb') as f:
        s = f.read().rstrip(b'\r\n')
    out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
    with open('/output/' + out_name, 'wb') as f:
        f.write(encode(s))

if __name__ == '__main__':
    main()
